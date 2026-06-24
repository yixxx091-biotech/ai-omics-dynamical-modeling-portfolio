"""Train and inspect the public LazyFormer-ODE capsule on synthetic data."""

from __future__ import annotations

import argparse
import csv
import json
import os
import random
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as plt
import numpy as np
import torch

from constraints import (
    delta_loss,
    derivative_loss,
    point_loss,
    semigroup_loss,
    weighted_objective,
)
from model import LazyFormerODECapsule, ModelConfig
from synthetic import coupled_system


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def metrics(prediction: np.ndarray, target: np.ndarray) -> dict[str, float]:
    error = prediction - target
    rmse = float(np.sqrt(np.mean(error**2)))
    variance = float(np.mean((target - target.mean()) ** 2))
    nmse = float(np.mean(error**2) / max(variance, 1e-8))
    pearson = float(np.corrcoef(prediction.ravel(), target.ravel())[0, 1])
    return {"pearson": pearson, "rmse": rmse, "nmse": nmse}


def train(args) -> tuple[LazyFormerODECapsule, np.ndarray, np.ndarray, dict]:
    set_seed(args.seed)
    data = coupled_system(
        samples=args.samples,
        steps=args.steps,
        features=args.features,
        seed=args.seed,
    )
    split = max(2, int(0.8 * len(data)))
    train_data = torch.tensor(data[:split])
    test_data = torch.tensor(data[split:])
    feature_mask = torch.ones(args.features)

    config = ModelConfig(
        features=args.features,
        hidden=args.hidden,
        refine_steps=args.refine_steps,
        max_time=max(64, args.steps + 1),
    )
    model = LazyFormerODECapsule(config)
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.learning_rate)
    weights = {
        "point": args.point_weight,
        "delta": args.delta_weight,
        "derivative": args.derivative_weight,
        "semigroup": args.semigroup_weight,
    }

    for _ in range(args.epochs):
        optimizer.zero_grad()
        predicted_states = [train_data[:, 0]]
        current = train_data[:, 0]
        point_total = current.new_zeros(())
        delta_total = current.new_zeros(())
        semi_total = current.new_zeros(())
        for time in range(args.steps - 1):
            time_index = torch.full((len(train_data),), time, dtype=torch.long)
            predicted = model.step(
                current,
                feature_mask,
                time_index,
                step_scale=args.step_scale,
            )
            point_total = point_total + point_loss(
                predicted, train_data[:, time + 1], feature_mask
            )
            delta_total = delta_total + delta_loss(
                predicted, train_data[:, time + 1], current, feature_mask
            )
            semi_total = semi_total + semigroup_loss(
                model,
                train_data[:, time],
                feature_mask,
                time_index,
                subdivisions=args.refine_steps,
            )
            predicted_states.append(predicted)
            current = predicted

        predicted_trajectory = torch.stack(predicted_states, dim=1)
        deriv = derivative_loss(predicted_trajectory, train_data, feature_mask)
        denominator = args.steps - 1
        loss = weighted_objective(
            point=point_total / denominator,
            delta=delta_total / denominator,
            derivative=deriv,
            semigroup=semi_total / denominator,
            weights=weights,
        )
        loss.backward()
        optimizer.step()

    model.eval()
    with torch.no_grad():
        prediction = model.rollout(
            test_data[:, 0],
            feature_mask,
            args.steps - 1,
            step_scale=args.step_scale,
        )
    result = metrics(prediction.numpy(), test_data.numpy())
    result["epochs"] = args.epochs
    result["seed"] = args.seed
    return model, prediction.numpy(), test_data.numpy(), result


def write_outputs(
    output_dir: Path,
    prediction: np.ndarray,
    target: np.ndarray,
    result: dict,
    args,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "metrics.json").write_text(
        json.dumps(result, indent=2) + "\n",
        encoding="utf-8",
    )
    (output_dir / "config.json").write_text(
        json.dumps(vars(args), indent=2, default=str) + "\n",
        encoding="utf-8",
    )

    with (output_dir / "trajectory.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time", "feature", "target", "prediction"])
        for time in range(target.shape[1]):
            for feature in range(target.shape[2]):
                writer.writerow(
                    [time, feature, target[0, time, feature], prediction[0, time, feature]]
                )

    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    for feature, axis in enumerate(axes.flat):
        axis.plot(target[0, :, feature], label="target", linewidth=2)
        axis.plot(prediction[0, :, feature], label="prediction", linestyle="--")
        axis.set_title(f"Feature {feature}")
        axis.set_xlabel("Time")
    axes.flat[0].legend(frameon=False)
    fig.suptitle("Synthetic held-out trajectory")
    fig.tight_layout()
    fig.savefig(output_dir / "trajectory.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--output-dir", type=Path, default=Path("demo_output"))
    result.add_argument("--seed", type=int, default=17)
    result.add_argument("--samples", type=int, default=64)
    result.add_argument("--steps", type=int, default=12)
    result.add_argument("--features", type=int, default=8)
    result.add_argument("--hidden", type=int, default=32)
    result.add_argument("--refine-steps", type=int, default=3)
    result.add_argument("--step-scale", type=float, default=1.0 / 3.0)
    result.add_argument("--learning-rate", type=float, default=3e-3)
    result.add_argument("--epochs", type=int, default=200)
    result.add_argument("--point-weight", type=float, default=1.0)
    result.add_argument("--delta-weight", type=float, default=0.5)
    result.add_argument("--derivative-weight", type=float, default=0.25)
    result.add_argument("--semigroup-weight", type=float, default=0.1)
    return result


def main() -> int:
    args = parser().parse_args()
    _, prediction, target, result = train(args)
    write_outputs(args.output_dir, prediction, target, result, args)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
