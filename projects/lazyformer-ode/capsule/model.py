"""Compact LazyFormer-ODE model for public technical review."""

from __future__ import annotations

from dataclasses import dataclass

import torch
import torch.nn as nn


def signed_log_score(
    values: torch.Tensor,
    epsilon: float = 1e-6,
    clip: float = 20.0,
) -> torch.Tensor:
    """Compress extreme scores while retaining their sign."""

    safe = torch.nan_to_num(values, nan=0.0, posinf=1e4, neginf=-1e4)
    transformed = torch.sign(safe) * torch.log1p(
        torch.abs(safe).clamp_min(epsilon)
    )
    return transformed.clamp(-clip, clip)


@dataclass(frozen=True)
class ModelConfig:
    features: int = 8
    hidden: int = 32
    refine_steps: int = 3
    max_time: int = 64
    use_time_embedding: bool = True

    def __post_init__(self) -> None:
        if min(self.features, self.hidden, self.refine_steps, self.max_time) <= 0:
            raise ValueError("all model dimensions must be positive")


class GeneWiseFocus(nn.Module):
    """Feature-wise Q/K focusing with raw-value reads and an explicit mask."""

    def __init__(self, config: ModelConfig):
        super().__init__()
        self.config = config
        self.query = nn.Linear(config.features, config.features, bias=False)
        self.key = nn.Linear(config.features, config.features, bias=False)
        self.time_embedding = (
            nn.Embedding(config.max_time, config.features)
            if config.use_time_embedding
            else None
        )

    def forward(
        self,
        values: torch.Tensor,
        feature_mask: torch.Tensor,
        time_index: torch.Tensor | None = None,
    ) -> torch.Tensor:
        if values.ndim != 2 or values.shape[-1] != self.config.features:
            raise ValueError(
                f"values must have shape (batch, {self.config.features})"
            )
        if feature_mask.shape != (self.config.features,):
            raise ValueError(
                f"feature_mask must have shape ({self.config.features},)"
            )

        mask = feature_mask.to(values).view(1, -1)
        raw_values = values * mask
        hidden = raw_values
        if self.time_embedding is not None:
            if time_index is None:
                raise ValueError("time_index is required")
            hidden = hidden + self.time_embedding(time_index)

        query = self.query(hidden)
        key = self.key(hidden)
        scores = query.unsqueeze(-1) * key.unsqueeze(1)
        pair_mask = mask.unsqueeze(-1) * mask.unsqueeze(1)
        scores = signed_log_score(scores) * pair_mask
        scores = scores.masked_fill(pair_mask == 0, -1e4)
        weights = torch.softmax(scores, dim=-1) * pair_mask
        weights = weights / weights.sum(dim=-1, keepdim=True).clamp_min(1e-8)
        focused = torch.bmm(weights, raw_values.unsqueeze(-1)).squeeze(-1)
        return focused * mask


class DeltaNetwork(nn.Module):
    """A bounded local update used as an Euler-style derivative estimate."""

    def __init__(self, config: ModelConfig):
        super().__init__()
        self.network = nn.Sequential(
            nn.Linear(config.features, config.hidden),
            nn.SiLU(),
            nn.Linear(config.hidden, config.hidden),
            nn.SiLU(),
            nn.Linear(config.hidden, config.features),
            nn.Tanh(),
        )

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return self.network(values)


class LazyFormerODECapsule(nn.Module):
    """Iterative focus-and-delta model with explicit Euler-style updates."""

    def __init__(self, config: ModelConfig):
        super().__init__()
        self.config = config
        self.focus = GeneWiseFocus(config)
        self.delta = DeltaNetwork(config)

    def step(
        self,
        values: torch.Tensor,
        feature_mask: torch.Tensor,
        time_index: torch.Tensor | None = None,
        *,
        refine_steps: int | None = None,
        step_scale: float = 1.0,
    ) -> torch.Tensor:
        mask = feature_mask.to(values).view(1, -1)
        state = values * mask
        repeats = self.config.refine_steps if refine_steps is None else refine_steps
        if repeats <= 0:
            raise ValueError("refine_steps must be positive")

        for _ in range(repeats):
            focused = self.focus(state, feature_mask, time_index)
            state = state + float(step_scale) * self.delta(focused)
            state = state * mask
        return state

    forward = step

    def rollout(
        self,
        initial: torch.Tensor,
        feature_mask: torch.Tensor,
        steps: int,
        *,
        step_scale: float = 1.0,
    ) -> torch.Tensor:
        if steps <= 0:
            raise ValueError("steps must be positive")
        states = [initial * feature_mask.to(initial).view(1, -1)]
        current = states[0]
        for time in range(steps):
            time_index = torch.full(
                (initial.shape[0],),
                time,
                dtype=torch.long,
                device=initial.device,
            )
            current = self.step(
                current,
                feature_mask,
                time_index,
                step_scale=step_scale,
            )
            states.append(current)
        return torch.stack(states, dim=1)
