"""Trajectory objectives used by the public LazyFormer-ODE capsule."""

from __future__ import annotations

import torch


def _masked_mean(values: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
    weights = mask.to(values)
    while weights.ndim < values.ndim:
        weights = weights.unsqueeze(0)
    weights = weights.expand_as(values)
    return (values * weights).sum() / weights.sum().clamp_min(1.0)


def point_loss(
    prediction: torch.Tensor,
    target: torch.Tensor,
    feature_mask: torch.Tensor,
) -> torch.Tensor:
    return _masked_mean((prediction - target).square(), feature_mask)


def delta_loss(
    prediction: torch.Tensor,
    target: torch.Tensor,
    current: torch.Tensor,
    feature_mask: torch.Tensor,
) -> torch.Tensor:
    return point_loss(
        prediction - current,
        target - current,
        feature_mask,
    )


def derivative_loss(
    predicted_trajectory: torch.Tensor,
    target_trajectory: torch.Tensor,
    feature_mask: torch.Tensor,
) -> torch.Tensor:
    if predicted_trajectory.shape[1] < 2:
        raise ValueError("derivative loss requires at least two time points")
    predicted_delta = torch.diff(predicted_trajectory, dim=1)
    target_delta = torch.diff(target_trajectory, dim=1)
    return _masked_mean(
        (predicted_delta - target_delta).square(),
        feature_mask,
    )


def semigroup_loss(
    model,
    state: torch.Tensor,
    feature_mask: torch.Tensor,
    time_index: torch.Tensor,
    *,
    subdivisions: int = 3,
) -> torch.Tensor:
    """Compare one full update with composed fractional updates."""

    if subdivisions <= 1:
        raise ValueError("subdivisions must exceed one")
    full = model.step(
        state,
        feature_mask,
        time_index,
        refine_steps=model.config.refine_steps,
        step_scale=1.0,
    )
    composed = state
    for _ in range(subdivisions):
        composed = model.step(
            composed,
            feature_mask,
            time_index,
            refine_steps=model.config.refine_steps,
            step_scale=1.0 / subdivisions,
        )
    return point_loss(composed, full, feature_mask)


def weighted_objective(
    *,
    point: torch.Tensor,
    delta: torch.Tensor,
    derivative: torch.Tensor,
    semigroup: torch.Tensor,
    weights: dict[str, float],
) -> torch.Tensor:
    losses = {
        "point": point,
        "delta": delta,
        "derivative": derivative,
        "semigroup": semigroup,
    }
    unknown = set(weights).difference(losses)
    if unknown:
        raise ValueError(f"unknown objective weights: {sorted(unknown)}")
    return sum(float(weights.get(name, 0.0)) * value for name, value in losses.items())
