"""SymPy tautology filter, dimensional-homogeneity verifier, and proof-obligation helper."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import sympy as sp


@dataclass(frozen=True)
class SymbolicAuditResult:
    lhs: str
    rhs: str
    relation: str
    simplified_diff: str
    is_algebraic_tautology: bool
    dimensionally_homogeneous: bool
    lhs_mass_dimension: float | None
    rhs_mass_dimension: float | None
    complexity_nodes: int
    notes: str


def _parse_expr(expr_str: str, symbols_map: Mapping[str, sp.Symbol]) -> sp.Expr:
    return sp.sympify(expr_str, locals=dict(symbols_map))


def infer_mass_dimension(expr: sp.Expr, mass_dims: Mapping[str, float]) -> float | None:
    """Check dimensional homogeneity in natural units (c = hbar = 1, dimension in powers of GeV).

    Returns the mass dimension if the expression is dimensionally homogeneous, else None.
    """
    if expr.is_Number or (expr.is_number and not expr.free_symbols):
        return 0.0
    if isinstance(expr, sp.Symbol):
        return float(mass_dims.get(expr.name, 0.0))
    if isinstance(expr, sp.Add):
        dims = [infer_mass_dimension(arg, mass_dims) for arg in expr.args]
        if any(d is None for d in dims):
            return None
        first = dims[0]
        if all(abs(d - first) < 1e-9 for d in dims[1:]):
            return first
        return None
    if isinstance(expr, sp.Mul):
        dims = [infer_mass_dimension(arg, mass_dims) for arg in expr.args]
        if any(d is None for d in dims):
            return None
        return float(sum(dims))
    if isinstance(expr, sp.Pow):
        base, exp = expr.args
        bdim = infer_mass_dimension(base, mass_dims)
        edim = infer_mass_dimension(exp, mass_dims)
        if bdim is None or edim is None:
            return None
        if abs(edim) > 1e-9:
            return None
        if abs(bdim) < 1e-9:
            return 0.0
        if exp.is_Number or (exp.is_number and not exp.free_symbols):
            return float(bdim * float(exp.evalf()))
        return None
    # Dimension-preserving functions (Abs, Min, Max)
    if isinstance(expr, (sp.Abs, sp.Min, sp.Max)):
        dims = [infer_mass_dimension(arg, mass_dims) for arg in expr.args]
        if any(d is None for d in dims):
            return None
        first = dims[0]
        if all(abs(d - first) < 1e-9 for d in dims[1:]):
            return first
        return None
    # Transcendental functions (sin, cos, exp, log, etc.) require dimensionless argument
    if isinstance(expr, sp.Function):
        dims = [infer_mass_dimension(arg, mass_dims) for arg in expr.args]
        if any(d is None or abs(d) > 1e-9 for d in dims):
            return None
        return 0.0
    return None


def audit_symbolic_candidate(
    lhs_str: str,
    rhs_str: str,
    relation: str = "==",
    mass_dims: Mapping[str, float] | None = None,
) -> SymbolicAuditResult:
    """Audit a candidate physical equation or inequality for tautologies & dimensional consistency.

    - Rejects trivial algebraic identities (e.g., (a+b)^2 - a^2 - b^2 == 2*a*b) for equalities.
    - Checks dimensional homogeneity in natural units (GeV^d).
    - Counts AST complexity nodes for Occam/MDL scoring.
    """
    mass_dims = dict(mass_dims or {})
    # Discover symbol names safely
    raw_lhs = sp.sympify(lhs_str)
    raw_rhs = sp.sympify(rhs_str)
    all_names = sorted({s.name for s in (raw_lhs.free_symbols | raw_rhs.free_symbols)})
    sym_map = {n: sp.Symbol(n, real=True) for n in all_names}

    lhs = _parse_expr(lhs_str, sym_map)
    rhs = _parse_expr(rhs_str, sym_map)
    diff = sp.simplify(lhs - rhs)

    is_tautology = False
    notes = []

    if relation in ("==", "="):
        if diff == 0 or sp.simplify(sp.expand(lhs - rhs)) == 0:
            is_tautology = True
            notes.append("Rejected: LHS - RHS simplifies identically to 0 (pure algebraic tautology).")
    elif relation in ("<=", "<", ">=", ">"):
        if diff == 0:
            is_tautology = True
            notes.append("Rejected: boundary expression reduces trivially to 0.")
    else:
        raise ValueError(f"Unsupported relation '{relation}'; expected ==, <=, <, >=, >")

    lhs_dim = infer_mass_dimension(lhs, mass_dims)
    rhs_dim = infer_mass_dimension(rhs, mass_dims)
    homogeneous = (
        lhs_dim is not None and rhs_dim is not None and abs(lhs_dim - rhs_dim) < 1e-9
    )
    if not homogeneous:
        notes.append(
            f"Dimensional mismatch in natural units (GeV^d): LHS={lhs_dim}, RHS={rhs_dim}."
        )
    else:
        notes.append(f"Dimensionally consistent (GeV^{lhs_dim:g}).")

    complexity = int(sp.count_ops(lhs) + sp.count_ops(rhs) + len(all_names))

    return SymbolicAuditResult(
        lhs=lhs_str,
        rhs=rhs_str,
        relation=relation,
        simplified_diff=str(diff),
        is_algebraic_tautology=is_tautology,
        dimensionally_homogeneous=homogeneous,
        lhs_mass_dimension=lhs_dim,
        rhs_mass_dimension=rhs_dim,
        complexity_nodes=complexity,
        notes=" ".join(notes),
    )
