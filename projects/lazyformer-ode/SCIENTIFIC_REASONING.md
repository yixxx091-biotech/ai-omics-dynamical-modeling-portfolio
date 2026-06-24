# Scientific reasoning behind LazyFormer-ODE

## 1. Biological problem

Single-cell and perturbation-omics studies often provide sparse observations
of a changing biological system. Cells are measured at selected time points,
under selected perturbations, and frequently in different cells rather than
as repeated measurements of the same cell.

Static differential-expression analysis is essential, but it does not by
itself describe how one state may move toward another. The modeling question
is therefore:

> Can a compact, inspectable update rule learn plausible state changes while
> preserving uncertainty about what the data do not establish?

The intended output is not a claim of causal truth. It is a structured
hypothesis about trajectories, interactions, and follow-up experiments.

## 2. Why an Euler-style neural differential model

An ordinary differential equation describes change as:

```text
dx/dt = f(x, t)
```

A first-order Euler approximation converts this into an update:

```text
x_next = x_current + step_size * f(x_current, t)
```

LazyFormer-ODE follows this update logic. A learned delta proposes a local
change, and repeated refinement steps approximate a flow through state space.
This form is attractive because the predicted change remains directly
inspectable and can be compared with the observed change.

The model is an approximation framework, not a numerical proof that the
underlying biology follows a uniquely identified ODE.

## 3. What the focusing layer contributes

High-dimensional omics measurements contain many variables, but only a subset
may be informative for a particular state or transition. The focusing layer
uses gene-wise query/key interactions to let the current state reweight
features before the delta is calculated.

The public capsule applies a signed logarithmic transform to extreme scores.
This retains direction while reducing domination by unusually large values.
It is intended as a robust focusing mechanism, not as biological attention
ground truth.

## 4. Time, refinement, and masks

Optional time embeddings let the update depend on the observation index when
time labels are available. Repeated refinements apply smaller learned updates
within one modeled step.

A feature mask ensures that absent, intentionally excluded, or unsupported
variables do not silently re-enter the model through dense transformations.
Masks are computational constraints; they do not solve missing-data bias.

## 5. Trajectory-consistency objectives

The research workflow uses several complementary questions:

- **Point fit:** Is the predicted next state close to the observed state?
- **Delta fit:** Is the predicted direction and magnitude of change correct?
- **Derivative fit:** Are local changes across adjacent observations
  consistent?
- **Semigroup consistency:** Does one full update approximately agree with
  composing smaller sub-updates?

Semigroup consistency is a regularizer for flow-like behavior. It does not
prove that the learned dynamics are continuous, autonomous, or causally
identified.

## 6. Biological and physical information

Mechanism-aware restrictions can enter through feature masks, prior-supported
edges, signs, bounded updates, known intervention targets, or penalties on
implausible trajectories. These restrictions should be treated as assumptions
that can improve focus while also introducing bias.

The public capsule demonstrates masks and trajectory consistency. The full
private research workspace contains additional experimental policies and
application-specific restrictions that are not released here.

## 7. Evidence currently shown

The public evidence includes three held-out rollout runs using the same
dataset, split, model scale, seed, preprocessing, epoch budget, and refinement
count. The runs show a tradeoff:

- one configuration gives lower RMSE and NMSE;
- another gives higher trajectory correlation;
- a stronger-fit regime is retained to inspect possible overfitting.

The portfolio does not select a single metric and call the model validated.
Unusual residuals or motifs may be biology, technical variation, noise, or
model hallucination.

No new model ablation is claimed in this release because the required compute
was not available for a controlled rerun.

## 8. What failed or remains ambiguous

- Higher-capacity fitting did not dominate every held-out metric.
- Directional AUC remained near chance in the retained runs.
- Small perturbation groups in the public CRISPR demonstration are
  insufficient for causal conclusions.
- State aggregation can hide within-state heterogeneity.
- Database agreement is supporting evidence, not independent experimental
  validation.

These limitations are part of the scientific result rather than inconvenient
details to remove.

## 9. Next experiments

The most useful next steps are:

1. replicate on an independent perturbation dataset;
2. compare inferred edges with held-out interventions rather than only
   databases;
3. bootstrap trajectories and report uncertainty;
4. test whether mechanism-informed masks improve held-out predictions without
   erasing unexpected biology;
5. evaluate whether predicted high-information time points improve an
   experimental sampling design.

The purpose of the model is to make these experiments more focused, not to
replace them.
