# LazyFormer-ODE evaluation evidence

This folder compares three held-out rollout experiments on the same
16-feature dataset and split.

| Run | Training emphasis | Selected epoch | Pearson | RMSE | NMSE | Directional AUC |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 26 | Fixed point, derivative, and semigroup weights | 369 | 0.8293 | **0.2588** | **0.3183** | 0.5089 |
| 28 | ReLoBRaLo over derivative and semigroup losses | 474 | **0.8416** | 0.2726 | 0.3534 | 0.4759 |
| 29 | ReLoBRaLo with stronger point/delta/derivative/semigroup fitting | 400 | 0.7999 | 0.2807 | 0.3747 | 0.4923 |

Run 29 is retained as an exploratory, slightly overfit regime. Its value is
not superior held-out accuracy. It is useful for examining whether
high-capacity, study-specific fits surface unusual trajectory motifs or
residual structures that conservative models smooth away.

Such deviations are hypotheses, not discoveries. They may represent
biological heterogeneity, measurement noise, batch effects, or model
hallucination. Any candidate insight requires replication, residual analysis,
and independent biological validation.

Machine-readable metrics and representative sample plots are in
[`evidence`](evidence/).
