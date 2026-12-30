"""Dual-Axis Scientific Evaluation: Verification Rigor (VR 0-10) vs Breakthrough Impact Scale (BIS 0-10).

Supports two equally rigorous tracks while preventing hype, curve-fitting, tautologies,
or already-published results from ever disguising themselves as a paradigm-shifting discovery:

  1. `empirical_anomaly` (default, 100% backwards-compatible):
     For data-driven anomalies/discrepancies breaking live SOTA MC tunes / SM predictions.
  2. `theory_first`:
     For strict 0-free-parameter first-principles theoretical laws that replace multi-parameter
     phenomenological MC tunes (or prove genuinely new exact bounds) and lock >= 3 sharp
     cross-regime predictions verified against unfolded data & out-of-distribution tests.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

TrackType = Literal["empirical_anomaly", "theory_first"]


@dataclass(frozen=True)
class BreakthroughImpactReport:
    d1_epistemic_surprise: float       # 0..2: empirical surprise OR 0-param explanatory compression
    d2_conceptual_novelty: float       # 0..2: new physics law/derivation vs known estimator
    d3_model_elimination_bite: float   # 0..2: eliminates live SOTA generator/paradigm OR replaces tuned MC
    d4_real_world_actionability: float # 0..2: locked falsifiable predictions / real-world consequence
    d5_cross_domain_reach: float       # 0..2: unified predictions across distinct physical regimes
    raw_sum: float
    bis_score: float                   # 0..10 after anti-hype hard ceilings
    applied_ceilings: list[str]
    tier_label: str
    passes_breakthrough_gate: bool     # True iff bis_score >= min_bis (default 5.0)
    track: TrackType = "empirical_anomaly"
    n_free_parameters: int = 0
    n_locked_cross_regime_predictions: int = 0


def score_breakthrough_impact(
    d1_epistemic_surprise: float,
    d2_conceptual_novelty: float,
    d3_model_elimination_bite: float,
    d4_real_world_actionability: float,
    d5_cross_domain_reach: float,
    min_bis: float = 5.0,
    *,
    track: TrackType = "empirical_anomaly",
    n_free_parameters: int = 0,
    n_locked_cross_regime_predictions: int = 0,
    is_curve_fit_or_tautology: bool = False,
    is_already_published: bool = False,
    beats_tuned_mc_out_of_distribution: bool = False,
    proves_new_exact_bound: bool = False,
) -> BreakthroughImpactReport:
    """Compute Breakthrough Impact Scale (BIS 0-10) with unbreakable anti-hype ceilings.

    Universal Anti-Hype Ceilings (BOTH tracks):
      1. Curve-Fit / Tautology Ceiling: is_curve_fit_or_tautology => BIS <= 3.0.
      2. Already-Published Ceiling: is_already_published => BIS <= 3.0.
      3. Known-MC / Zero-Surprise Ceiling: d1_epistemic_surprise <= 0.0 => BIS <= 3.0.
      4. Straw-Man Null Ceiling: d3_model_elimination_bite < 1.0 => BIS <= 3.5.

    Additional Theory-First Ceilings (track == "theory_first"):
      5. Strict 0-Free-Parameter Ceiling:
         - n_free_parameters >= 2 => BIS <= 3.5 (phenomenological fit, NOT a fundamental law)
         - n_free_parameters == 1 => BIS <= 5.5 (single-parameter model, cannot reach BIS 8.5-9.5+)
      6. Cross-Regime Universality Ceiling:
         - n_locked_cross_regime_predictions < 3 => BIS <= 6.0
      7. Out-of-Distribution / Exact-Bound Gate:
         - Neither beats_tuned_mc_out_of_distribution nor proves_new_exact_bound => BIS <= 5.0
    """
    if track not in ("empirical_anomaly", "theory_first"):
        raise ValueError(f"Unknown BIS track {track!r}; expected 'empirical_anomaly' or 'theory_first'")
    if n_free_parameters < 0:
        raise ValueError(f"n_free_parameters must be >= 0, got {n_free_parameters}")
    if n_locked_cross_regime_predictions < 0:
        raise ValueError(
            f"n_locked_cross_regime_predictions must be >= 0, got {n_locked_cross_regime_predictions}"
        )

    dims = [
        d1_epistemic_surprise,
        d2_conceptual_novelty,
        d3_model_elimination_bite,
        d4_real_world_actionability,
        d5_cross_domain_reach,
    ]
    for v in dims:
        if not (0.0 <= v <= 2.0):
            raise ValueError(f"Each BIS dimension must lie in [0.0, 2.0], got {v}")

    raw_sum = round(sum(dims), 2)
    bis = raw_sum
    ceilings: list[str] = []

    def _cap(limit: float, reason: str) -> None:
        nonlocal bis
        if bis > limit:
            bis = limit
            ceilings.append(reason)

    # Universal ceilings (apply to both tracks)
    if is_curve_fit_or_tautology:
        _cap(3.0, "CURVE_FIT_OR_TAUTOLOGY_CEILING (BIS capped at <= 3.0/10)")
    if is_already_published:
        _cap(3.0, "ALREADY_PUBLISHED_CEILING (BIS capped at <= 3.0/10)")
    if d1_epistemic_surprise <= 0.0:
        _cap(3.0, "KNOWN_MC_CEILING (D1 == 0.0 => BIS capped at <= 3.0/10)")
    if d3_model_elimination_bite < 1.0:
        _cap(3.5, "STRAWMAN_NULL_CEILING (D3 < 1.0 => BIS capped at <= 3.5/10)")

    # Theory-first strict gates
    if track == "theory_first":
        if n_free_parameters >= 2:
            _cap(3.5, f"MULTI_FREE_PARAM_CEILING (n_free_parameters={n_free_parameters} >= 2 => BIS <= 3.5/10)")
        elif n_free_parameters == 1:
            _cap(5.5, "SINGLE_FREE_PARAM_CEILING (n_free_parameters=1 => BIS <= 5.5/10; 0 required for breakthrough)")
        if n_locked_cross_regime_predictions < 3:
            _cap(
                6.0,
                f"CROSS_REGIME_CEILING (n_locked_cross_regime_predictions={n_locked_cross_regime_predictions} < 3 => BIS <= 6.0/10)",
            )
        if not (beats_tuned_mc_out_of_distribution or proves_new_exact_bound):
            _cap(
                5.0,
                "OOD_OR_EXACT_BOUND_CEILING (must beat tuned MC OOD or prove genuinely new exact bound => BIS <= 5.0/10)",
            )

    bis = round(bis, 2)
    if bis < 3.0:
        tier = "METHODOLOGICAL_OR_KNOWN_PHYSICS (0-3/10)"
    elif bis < 5.0:
        tier = "INCREMENTAL_PHENOMENOLOGY (3-5/10)"
    elif bis < 7.0:
        tier = "HIGH_IMPACT_DISCREPANCY_OR_SOTA_FALSIFICATION (5-7/10)"
    elif bis < 8.5:
        tier = "MAJOR_PHYSICAL_ANOMALY_OR_NEW_LAW (7-8.5/10)"
    else:
        tier = "PARADIGM_SHIFT_DISCOVERY (8.5-10/10)"

    return BreakthroughImpactReport(
        d1_epistemic_surprise=d1_epistemic_surprise,
        d2_conceptual_novelty=d2_conceptual_novelty,
        d3_model_elimination_bite=d3_model_elimination_bite,
        d4_real_world_actionability=d4_real_world_actionability,
        d5_cross_domain_reach=d5_cross_domain_reach,
        raw_sum=raw_sum,
        bis_score=bis,
        applied_ceilings=ceilings,
        tier_label=tier,
        passes_breakthrough_gate=(bis >= min_bis),
        track=track,
        n_free_parameters=n_free_parameters,
        n_locked_cross_regime_predictions=n_locked_cross_regime_predictions,
    )
