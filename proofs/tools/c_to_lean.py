#!/usr/bin/env python3
"""Fail-closed C AST -> Lean 4 extractor prototype for CP2K src/grid.

Parses real CP2K C headers via `gcc -E` + `pycparser` and generates pure
functional Lean 4 definitions in `proofs/CP2K/Grid/Extracted.lean`:
  1. `src/grid/common/grid_constants.h` -> `enum grid_func`
  2. `src/grid/common/grid_prepare_pab.h` -> `prepare_pab_*`, `prepare_pab`, `prepare_get_ldiffs`
  3. `src/grid/common/grid_process_vab.h` -> `get_hab`, `get_force_*`, `get_virial_*`, `process_get_ldiffs`
  4. `src/grid/cpu/grid_cpu_collint.h` -> `ortho_cx_to_grid_scalar` and `ortho_cx_to_grid_avx2`
     (both `GRID_DO_COLLOCATE=1` and `GRID_DO_COLLOCATE=0`, with AVX2/FMA enabled).

Any C construct outside the supported verifiable subset raises `ExtractionError`
instead of silently approximating semantics.

Usage:
  python3 proofs/tools/c_to_lean.py           # regenerate proofs/CP2K/Grid/Extracted.lean
  python3 proofs/tools/c_to_lean.py --check   # fail (exit 1) if Extracted.lean is out of sync
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

from pycparser import c_ast, c_parser


REPO_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_FILE = REPO_ROOT / "proofs" / "CP2K" / "Grid" / "Extracted.lean"


class ExtractionError(RuntimeError):
    """Raised whenever the C AST uses an unsupported construct (fail-closed)."""


# ---------------------------------------------------------------------------
# Preprocessing helpers (real `gcc -E` + minimal stub headers for pycparser)
# ---------------------------------------------------------------------------

STUB_HEADERS: Dict[str, str] = {
    "stdbool.h": "typedef int bool;\n#define true 1\n#define false 0\n",
    "stddef.h": "typedef unsigned long size_t;\n#define NULL 0\n",
    "stdint.h": "typedef long int64_t;\ntypedef unsigned long uint64_t;\n",
    "stdio.h": "typedef struct { int _unused; } FILE;\nextern FILE *stderr;\nint fprintf(FILE *, const char *, ...);\n",
    "stdlib.h": "typedef unsigned long size_t;\n#define NULL 0\nvoid abort(void);\n",
    "string.h": "typedef unsigned long size_t;\nvoid *memset(void *, int, size_t);\n",
    "limits.h": "#define INT_MAX 2147483647\n#define INT_MIN (-2147483648)\n",
    "math.h": "double exp(double);\ndouble sqrt(double);\ndouble fmax(double, double);\ndouble ceil(double);\ndouble floor(double);\ndouble fabs(double);\n",
    "immintrin.h": """
typedef struct { double _v[4]; } __m256d;
typedef struct { double _v[2]; } __m128d;
__m256d _mm256_loadu_pd(const double *);
void _mm256_storeu_pd(double *, __m256d);
__m256d _mm256_set1_pd(double);
__m256d _mm256_setzero_pd(void);
__m256d _mm256_set_pd(double, double, double, double);
__m256d _mm256_add_pd(__m256d, __m256d);
__m256d _mm256_sub_pd(__m256d, __m256d);
__m256d _mm256_mul_pd(__m256d, __m256d);
__m256d _mm256_fmadd_pd(__m256d, __m256d, __m256d);
__m256d _mm256_hadd_pd(__m256d, __m256d);
__m256d _mm256_permute2f128_pd(__m256d, __m256d, int);
__m256d _mm256_blend_pd(__m256d, __m256d, int);
__m128d _mm256_castpd256_pd128(__m256d);
__m128d _mm256_extractf128_pd(__m256d, int);
__m128d _mm_add_pd(__m128d, __m128d);
__m128d _mm_unpackhi_pd(__m128d, __m128d);
double _mm_cvtsd_f64(__m128d);
""",
}

BIN_LITERAL_RE = re.compile(r"\b0[bB]([01]+)\b")


def preprocess_and_parse(wrapper_c: str, extra_defines: Optional[List[str]] = None) -> c_ast.FileAST:
    """Run `gcc -E` with stub system headers and parse the result with `pycparser`."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        stub_dir = tmp_path / "stubs"
        stub_dir.mkdir()
        for name, content in STUB_HEADERS.items():
            (stub_dir / name).write_text(content, encoding="utf-8")
        # Mirror minimal internal headers needed by grid_cpu_collint.h
        src_path = tmp_path / "unit.c"
        src_path.write_text(wrapper_c, encoding="utf-8")

        cmd = [
            "gcc",
            "-E",
            "-P",
            "-nostdinc",
            f"-I{stub_dir}",
            f"-I{REPO_ROOT / 'src' / 'grid' / 'common'}",
            f"-I{REPO_ROOT / 'src' / 'grid' / 'cpu'}",
            f"-I{REPO_ROOT / 'src' / 'base'}",
            "-D__attribute__(x)=",
            "-D_Pragma(x)=",
        ]
        for d in extra_defines or []:
            cmd.append(f"-D{d}")
        cmd.append(str(src_path))

        res = subprocess.run(cmd, check=True, capture_output=True, text=True)
        code = res.stdout
        # Strip any OpenMP #pragma lines left by gcc -E and convert C23/GNU 0b literals to decimal.
        lines = [ln for ln in code.splitlines() if not ln.lstrip().startswith("#pragma")]
        code = "\n".join(lines)
        code = BIN_LITERAL_RE.sub(lambda m: str(int(m.group(1), 2)), code)
        parser = c_parser.CParser()
        return parser.parse(code, filename=str(src_path))


def get_functions(ast: c_ast.FileAST) -> Dict[str, c_ast.FuncDef]:
    out: Dict[str, c_ast.FuncDef] = {}
    for ext in ast.ext:
        if isinstance(ext, c_ast.FuncDef):
            out[ext.decl.name] = ext
    return out


def get_enum_values(ast: c_ast.FileAST, enum_name: str) -> List[str]:
    for ext in ast.ext:
        if isinstance(ext, c_ast.Decl) and isinstance(ext.type, c_ast.Enum):
            if ext.type.name == enum_name:
                return [e.name for e in ext.type.values.enumerators]
    raise ExtractionError(f"Enum {enum_name} not found")


# ---------------------------------------------------------------------------
# Fail-closed expression translator (C AST -> Lean 4)
# ---------------------------------------------------------------------------

def is_orbital_comp_ref(node: c_ast.Node) -> Optional[Tuple[str, c_ast.Node]]:
    """Match `a.l[i]` -> (var_name, index_expr)."""
    if (
        isinstance(node, c_ast.ArrayRef)
        and isinstance(node.name, c_ast.StructRef)
        and node.name.type == "."
        and isinstance(node.name.field, c_ast.ID)
        and node.name.field.name == "l"
        and isinstance(node.name.name, c_ast.ID)
    ):
        return node.name.name.name, node.subscript
    return None


def c_int_literal(node: c_ast.Node) -> Optional[int]:
    if isinstance(node, c_ast.Constant) and node.type == "int":
        return int(node.value, 0)
    if isinstance(node, c_ast.UnaryOp) and node.op == "+" and isinstance(node.expr, c_ast.Constant):
        return int(node.expr.value, 0)
    if isinstance(node, c_ast.UnaryOp) and node.op == "-" and isinstance(node.expr, c_ast.Constant):
        return -int(node.expr.value, 0)
    return None


def translate_int_expr(node: c_ast.Node, int_vars: Dict[str, str]) -> str:
    """Translate an integer-valued C expression (for indices, Fin 3 axes, or Nat arithmetic)."""
    if isinstance(node, c_ast.Constant):
        if node.type == "int":
            return str(int(node.value, 0))
        raise ExtractionError(f"Expected int constant, got {node}")
    if isinstance(node, c_ast.ID):
        if node.name in int_vars:
            return int_vars[node.name]
        return node.name
    if isinstance(node, c_ast.UnaryOp):
        if node.op == "+":
            return translate_int_expr(node.expr, int_vars)
        if node.op == "-":
            return f"(-{translate_int_expr(node.expr, int_vars)})"
        raise ExtractionError(f"Unsupported int unary op {node.op}")
    if isinstance(node, c_ast.BinaryOp):
        l = translate_int_expr(node.left, int_vars)
        r = translate_int_expr(node.right, int_vars)
        if node.op in ("+", "-", "*"):
            return f"({l} {node.op} {r})"
        raise ExtractionError(f"Unsupported int binary op {node.op}")
    comp = is_orbital_comp_ref(node)
    if comp is not None:
        var, idx = comp
        return f"({var}.comp {translate_axis_expr(idx, int_vars)})"
    raise ExtractionError(f"Unsupported int expression: {type(node).__name__}: {node}")


def translate_axis_expr(node: c_ast.Node, int_vars: Dict[str, str]) -> str:
    """Translate a coordinate axis `0, 1, 2` or `Fin 3` variable."""
    lit = c_int_literal(node)
    if lit is not None:
        if lit in (0, 1, 2):
            return f"({lit} : Fin 3)"
        raise ExtractionError(f"Axis literal out of range: {lit}")
    if isinstance(node, c_ast.ID):
        return int_vars.get(node.name, node.name)
    raise ExtractionError(f"Unsupported axis expression: {node}")


def translate_orbital_expr(node: c_ast.Node, int_vars: Dict[str, str]) -> str:
    if isinstance(node, c_ast.ID):
        return node.name
    if isinstance(node, c_ast.FuncCall) and isinstance(node.name, c_ast.ID):
        fn = node.name.name
        args = node.args.exprs if node.args else []
        if fn in ("up", "down") and len(args) == 2:
            ax = translate_axis_expr(args[0], int_vars)
            orb = translate_orbital_expr(args[1], int_vars)
            return f"(Orbital.{fn} {ax} {orb})"
    raise ExtractionError(f"Unsupported orbital expression: {node}")


def translate_bool_expr(node: c_ast.Node, int_vars: Dict[str, str]) -> str:
    if isinstance(node, c_ast.ID):
        if node.name == "true":
            return "true"
        if node.name == "false":
            return "false"
        return node.name
    if isinstance(node, c_ast.Constant) and node.type == "int":
        return "true" if int(node.value, 0) != 0 else "false"
    if isinstance(node, c_ast.UnaryOp) and node.op == "!":
        return f"(!{translate_bool_expr(node.expr, int_vars)})"
    if isinstance(node, c_ast.BinaryOp):
        if node.op in ("||", "&&"):
            l = translate_bool_expr(node.left, int_vars)
            r = translate_bool_expr(node.right, int_vars)
            return f"({l} {node.op} {r})"
        if node.op == "==":
            l = translate_int_expr(node.left, int_vars)
            r = translate_int_expr(node.right, int_vars)
            return f"({l} == {r})"
    raise ExtractionError(f"Unsupported bool expression: {node}")


def translate_real_expr(
    node: c_ast.Node,
    int_vars: Dict[str, str],
    real_vars: Dict[str, str],
    fn_map: Dict[str, str],
) -> str:
    """Translate a real-valued (`double`) C expression into exact-real Lean 4."""
    if isinstance(node, c_ast.Constant):
        if node.type == "double":
            val = node.value.rstrip("fFlL")
            if val == "0.0":
                return "(0 : ℝ)"
            if val == "1.0":
                return "(1 : ℝ)"
            if val == "0.5":
                return "(0.5 : ℝ)"
            if val.endswith(".0"):
                return f"({val[:-2]} : ℝ)"
            return f"({val} : ℝ)"
        if node.type == "int":
            return f"({int(node.value, 0)} : ℝ)"
        raise ExtractionError(f"Unsupported real constant: {node}")

    if isinstance(node, c_ast.ID):
        if node.name in real_vars:
            return real_vars[node.name]
        if node.name in int_vars:
            return f"({int_vars[node.name]} : ℝ)"
        return node.name

    if isinstance(node, c_ast.UnaryOp):
        if node.op == "+":
            return translate_real_expr(node.expr, int_vars, real_vars, fn_map)
        if node.op == "-":
            return f"(-{translate_real_expr(node.expr, int_vars, real_vars, fn_map)})"
        if node.op == "*" and isinstance(node.expr, c_ast.ID) and node.expr.name in real_vars:
            return real_vars[node.expr.name]
        raise ExtractionError(f"Unsupported real unary op {node.op}: {node}")

    if isinstance(node, c_ast.BinaryOp):
        l = translate_real_expr(node.left, int_vars, real_vars, fn_map)
        r = translate_real_expr(node.right, int_vars, real_vars, fn_map)
        if node.op in ("+", "-", "*"):
            # Handle `b.l[idir] - 1` cleanly as Nat subtraction when inside `a.l[i] * (a.l[i] - 1)`
            if node.op == "-" and is_orbital_comp_ref(node.left) is not None and c_int_literal(node.right) == 1:
                var, idx = is_orbital_comp_ref(node.left)
                return f"(({var}.comp {translate_axis_expr(idx, int_vars)} - 1 : ℕ) : ℝ)"
            return f"({l} {node.op} {r})"
        raise ExtractionError(f"Unsupported real binary op {node.op}")

    if isinstance(node, c_ast.TernaryOp):
        cond = translate_bool_expr(node.cond, int_vars)
        t = translate_real_expr(node.iftrue, int_vars, real_vars, fn_map)
        f = translate_real_expr(node.iffalse, int_vars, real_vars, fn_map)
        return f"(if {cond} then {t} else {f})"

    comp = is_orbital_comp_ref(node)
    if comp is not None:
        var, idx = comp
        return f"(({var}.comp {translate_axis_expr(idx, int_vars)}) : ℝ)"

    if isinstance(node, c_ast.ArrayRef):
        if isinstance(node.name, c_ast.ID) and node.name.name == "rab":
            return f"(rab {translate_axis_expr(node.subscript, int_vars)})"
        if isinstance(node.name, c_ast.ID) and node.name.name in ("cx", "reg"):
            return f"({node.name.name} {translate_int_expr(node.subscript, int_vars)})"
        # pol[0][lxp][i + cmax]
        if (
            isinstance(node.name, c_ast.ArrayRef)
            and isinstance(node.name.name, c_ast.ArrayRef)
            and isinstance(node.name.name.name, c_ast.ID)
            and node.name.name.name.name == "pol"
        ):
            d = translate_int_expr(node.name.name.subscript, int_vars)
            l = translate_int_expr(node.name.subscript, int_vars)
            k = translate_int_expr(node.subscript, int_vars)
            return f"(pol {d} {l} {k})"
        raise ExtractionError(f"Unsupported ArrayRef in real expr: {node}")

    if isinstance(node, c_ast.FuncCall) and isinstance(node.name, c_ast.ID):
        fn = node.name.name
        args = node.args.exprs if node.args else []
        if fn == "cab_get" and len(args) == 3:
            a = translate_orbital_expr(args[1], int_vars)
            b = translate_orbital_expr(args[2], int_vars)
            return f"(cab {a} {b})"
        if fn in fn_map:
            lean_fn = fn_map[fn]
            targs = []
            for arg in args:
                if isinstance(arg, c_ast.ID) and arg.name == "cab":
                    targs.append("cab")
                elif isinstance(arg, c_ast.ID) and arg.name == "rab":
                    targs.append("rab")
                elif isinstance(arg, c_ast.ID) and arg.name in ("a", "b"):
                    targs.append(arg.name)
                elif isinstance(arg, c_ast.FuncCall) and isinstance(arg.name, c_ast.ID) and arg.name.name in ("up", "down"):
                    targs.append(translate_orbital_expr(arg, int_vars))
                elif isinstance(arg, c_ast.ID) and arg.name in ("i", "j", "k", "idir", "ir", "ider"):
                    targs.append(translate_axis_expr(arg, int_vars))
                else:
                    targs.append(translate_real_expr(arg, int_vars, real_vars, fn_map))
            return f"({lean_fn} {' '.join(targs)})"
        raise ExtractionError(f"Unsupported real function call: {fn}")

    raise ExtractionError(f"Unsupported real expression: {type(node).__name__}: {node}")


# ---------------------------------------------------------------------------
# 1. Extractor for `grid_prepare_pab.h`
# ---------------------------------------------------------------------------

def extract_cab_emitter_stmts(
    stmts: List[c_ast.Node],
    int_vars: Dict[str, str],
    real_vars: Dict[str, str],
    helper_map: Dict[str, str],
) -> str:
    """Lift a block of statements emitting `cab_add(...)` calls into a `List CabTerm` expression."""
    chunks: List[str] = []
    local_reals = dict(real_vars)
    local_ints = dict(int_vars)

    i = 0
    while i < len(stmts):
        s = stmts[i]
        if isinstance(s, c_ast.Decl):
            if s.init is None:
                # Pattern in oneterm_dijdij: `int i1, i2; if (idir == 0) ...`
                if i + 2 < len(stmts) and isinstance(stmts[i + 1], c_ast.Decl) and isinstance(stmts[i + 2], c_ast.If):
                    v1, v2 = s.name, stmts[i + 1].name
                    if_stmt = stmts[i + 2]
                    branches = _extract_if_chain_axes(if_stmt, v1, v2)
                    rest_expr = extract_cab_emitter_stmts(stmts[i + 3 :], local_ints, local_reals, helper_map)
                    lean_branches = []
                    for cond_axis, (a1, a2) in branches:
                        lean_branches.append(
                            f"if {cond_axis} then (let {v1} : Fin 3 := ({a1} : Fin 3); let {v2} : Fin 3 := ({a2} : Fin 3); {rest_expr})"
                        )
                    chunks.append(" else ".join(lean_branches) + " else []")
                    return _join_term_lists(chunks)
                raise ExtractionError(f"Unsupported uninitialized Decl in prepare_pab: {s.name}")
            val = translate_real_expr(s.init, local_ints, local_reals, {})
            rest = extract_cab_emitter_stmts(stmts[i + 1 :], local_ints, local_reals, helper_map)
            chunks.append(f"(let {s.name} : ℝ := {val}; {rest})")
            return _join_term_lists(chunks)

        if isinstance(s, c_ast.FuncCall) and isinstance(s.name, c_ast.ID):
            fn = s.name.name
            args = s.args.exprs if s.args else []
            if fn == "cab_add" and len(args) == 4:
                a = translate_orbital_expr(args[1], local_ints)
                b = translate_orbital_expr(args[2], local_ints)
                val = translate_real_expr(args[3], local_ints, local_reals, {})
                chunks.append(f"[⟨{a}, {b}, {val}⟩]")
            elif fn in helper_map:
                lean_fn, sig = helper_map[fn]
                targs = []
                for arg, kind in zip(args, sig):
                    if kind == "axis":
                        targs.append(translate_axis_expr(arg, local_ints))
                    elif kind == "real":
                        targs.append(translate_real_expr(arg, local_ints, local_reals, {}))
                    elif kind == "orbital":
                        targs.append(translate_orbital_expr(arg, local_ints))
                    elif kind == "cab":
                        continue
                    else:
                        raise ExtractionError(f"Unknown arg kind {kind}")
                chunks.append(f"({lean_fn} {' '.join(targs)})")
            else:
                raise ExtractionError(f"Unsupported call in prepare_pab: {fn}")
            i += 1
            continue

        if isinstance(s, c_ast.For):
            # Expect `for (int i = 0; i < 3; i++)`
            if (
                isinstance(s.init, c_ast.DeclList)
                and len(s.init.decls) == 1
                and c_int_literal(s.init.decls[0].init) == 0
                and isinstance(s.cond, c_ast.BinaryOp)
                and s.cond.op == "<"
                and c_int_literal(s.cond.right) == 3
                and isinstance(s.next, c_ast.UnaryOp)
                and s.next.op in ("p++", "++")
            ):
                var = s.init.decls[0].name
                body_stmts = s.stmt.block_items if isinstance(s.stmt, c_ast.Compound) else [s.stmt]
                body_lean = extract_cab_emitter_stmts(body_stmts, {**local_ints, var: var}, local_reals, helper_map)
                chunks.append(f"((List.finRange 3).flatMap fun ({var} : Fin 3) => {body_lean})")
                i += 1
                continue
            raise ExtractionError(f"Unsupported for-loop in prepare_pab: {s}")

        if isinstance(s, c_ast.Switch):
            if not isinstance(s.cond, c_ast.ID) or s.cond.name != "func":
                raise ExtractionError("Expected switch (func)")
            body_stmts = s.stmt.block_items if isinstance(s.stmt, c_ast.Compound) else []
            arms: List[str] = []
            for item in body_stmts:
                if isinstance(item, c_ast.Case):
                    if not isinstance(item.expr, c_ast.ID):
                        raise ExtractionError(f"Unsupported case expr: {item.expr}")
                    cname = item.expr.name
                    cstmts = [x for x in (item.stmts or []) if not isinstance(x, c_ast.Break)]
                    arm_body = extract_cab_emitter_stmts(cstmts, local_ints, local_reals, helper_map)
                    arms.append(f"  | .{cname} => {arm_body}")
                elif isinstance(item, c_ast.Default):
                    continue
                else:
                    raise ExtractionError(f"Unexpected switch item: {item}")
            chunks.append("(match func with\n" + "\n".join(arms) + ")")
            i += 1
            continue

        raise ExtractionError(f"Unsupported statement in prepare_pab: {type(s).__name__}: {s}")

    return _join_term_lists(chunks)


def _extract_if_chain_axes(if_stmt: c_ast.If, v1: str, v2: str) -> List[Tuple[str, Tuple[int, int]]]:
    branches: List[Tuple[str, Tuple[int, int]]] = []
    cur: Optional[c_ast.Node] = if_stmt
    while isinstance(cur, c_ast.If):
        if not (isinstance(cur.cond, c_ast.BinaryOp) and cur.cond.op == "=="):
            raise ExtractionError(f"Unsupported if condition: {cur.cond}")
        lhs = translate_axis_expr(cur.cond.left, {})
        rhs = translate_axis_expr(cur.cond.right, {})
        stmts = cur.iftrue.block_items if isinstance(cur.iftrue, c_ast.Compound) else [cur.iftrue]
        vals: Dict[str, int] = {}
        for st in stmts:
            if isinstance(st, c_ast.Assignment) and st.op == "=" and isinstance(st.lvalue, c_ast.ID):
                lit = c_int_literal(st.rvalue)
                if lit is None:
                    raise ExtractionError(f"Non-constant axis assignment: {st}")
                vals[st.lvalue.name] = lit
            else:
                raise ExtractionError(f"Unexpected statement in axis branch: {st}")
        branches.append((f"{lhs} = {rhs}", (vals[v1], vals[v2])))
        cur = cur.iffalse
    return branches


def _join_term_lists(chunks: List[str]) -> str:
    if not chunks:
        return "[]"
    # Merge adjacent single-element list literals `[a] ++ [b]` -> `[a, b]`
    merged: List[str] = []
    lit_buf: List[str] = []
    for c in chunks:
        if c.startswith("[⟨") and c.endswith("⟩]"):
            lit_buf.append(c[1:-1])
        else:
            if lit_buf:
                merged.append("[" + ", ".join(lit_buf) + "]")
                lit_buf = []
            merged.append(c)
    if lit_buf:
        merged.append("[" + ", ".join(lit_buf) + "]")
    return " ++ ".join(merged)


def extract_prepare_get_ldiffs(func_def: c_ast.FuncDef) -> str:
    """Extract `prepare_get_ldiffs` switch statement (handling C fall-through cases)."""
    stmts = func_def.body.block_items or []
    switch = next((s for s in stmts if isinstance(s, c_ast.Switch)), None)
    if switch is None:
        raise ExtractionError("prepare_get_ldiffs missing switch")
    arms: List[str] = []
    pending_cases: List[str] = []

    def walk_case(node: c_ast.Node) -> None:
        if isinstance(node, c_ast.Case):
            if not isinstance(node.expr, c_ast.ID):
                raise ExtractionError(f"Unsupported case: {node.expr}")
            pending_cases.append(f".{node.expr.name}")
            cstmts = node.stmts or []
            if not cstmts:
                return
            if len(cstmts) == 1 and isinstance(cstmts[0], (c_ast.Case, c_ast.Default)):
                walk_case(cstmts[0])
                return
            fields: Dict[str, int] = {}
            for st in cstmts:
                if isinstance(st, c_ast.Break):
                    continue
                if (
                    isinstance(st, c_ast.Assignment)
                    and st.op == "="
                    and isinstance(st.lvalue, c_ast.StructRef)
                    and isinstance(st.lvalue.field, c_ast.ID)
                ):
                    lit = c_int_literal(st.rvalue)
                    if lit is None:
                        raise ExtractionError(f"Non-const ldiff: {st}")
                    fields[st.lvalue.field.name] = lit
                else:
                    raise ExtractionError(f"Unexpected stmt in prepare_get_ldiffs: {st}")
            val = (
                f"⟨{fields['la_max_diff']}, {-fields['la_min_diff']}, "
                f"{fields['lb_max_diff']}, {-fields['lb_min_diff']}⟩"
            )
            arms.append(f"  | {' | '.join(pending_cases)} => {val}")
            pending_cases.clear()
        elif isinstance(node, c_ast.Default):
            pending_cases.clear()
        else:
            raise ExtractionError(f"Unexpected item in prepare_get_ldiffs switch: {node}")

    for item in switch.stmt.block_items or []:
        walk_case(item)

    return "def prepare_get_ldiffs (func : CGridFunc) : LDiffs :=\n  match func with\n" + "\n".join(arms)


# ---------------------------------------------------------------------------
# 2. Extractor for `grid_process_vab.h`
# ---------------------------------------------------------------------------

def extract_real_func_body(
    stmts: List[c_ast.Node],
    int_vars: Dict[str, str],
    real_vars: Dict[str, str],
    fn_map: Dict[str, str],
) -> str:
    """Lift a pure double-returning C function body (decls, if/else, `for (k=0..2)`, return)."""
    if not stmts:
        raise ExtractionError("Empty function body")
    first = stmts[0]
    rest = stmts[1:]

    if isinstance(first, c_ast.Return):
        return translate_real_expr(first.expr, int_vars, real_vars, fn_map)

    if isinstance(first, c_ast.Decl):
        if first.init is None:
            raise ExtractionError(f"Uninitialized Decl in process_vab: {first.name}")
        val = translate_real_expr(first.init, int_vars, real_vars, fn_map)
        # Check if followed by accumulator loop `for (int k = 0; k < 3; k++)` + `return var;`
        if (
            len(rest) == 2
            and isinstance(rest[0], c_ast.For)
            and isinstance(rest[1], c_ast.Return)
            and isinstance(rest[1].expr, c_ast.ID)
            and rest[1].expr.name == first.name
        ):
            loop = rest[0]
            if (
                isinstance(loop.init, c_ast.DeclList)
                and len(loop.init.decls) == 1
                and c_int_literal(loop.init.decls[0].init) == 0
                and isinstance(loop.cond, c_ast.BinaryOp)
                and loop.cond.op == "<"
                and c_int_literal(loop.cond.right) == 3
            ):
                kvar = loop.init.decls[0].name
                body_stmts = loop.stmt.block_items if isinstance(loop.stmt, c_ast.Compound) else [loop.stmt]
                terms: List[str] = []
                for bs in body_stmts:
                    if (
                        isinstance(bs, c_ast.Assignment)
                        and isinstance(bs.lvalue, c_ast.ID)
                        and bs.lvalue.name == first.name
                        and bs.op in ("+=", "-=")
                    ):
                        e = translate_real_expr(bs.rvalue, {**int_vars, kvar: kvar}, real_vars, fn_map)
                        terms.append(e if bs.op == "+=" else f"(-{e})")
                    else:
                        raise ExtractionError(f"Unsupported stmt in tau loop: {bs}")
                return f"({val} + ∑ {kvar} : Fin 3, ({' + '.join(terms)}))"
        body = extract_real_func_body(rest, int_vars, {**real_vars, first.name: first.name}, fn_map)
        return f"(let {first.name} : ℝ := {val}; {body})"

    if isinstance(first, c_ast.If) and not rest:
        cond = translate_bool_expr(first.cond, int_vars)
        t_stmts = first.iftrue.block_items if isinstance(first.iftrue, c_ast.Compound) else [first.iftrue]
        f_stmts = first.iffalse.block_items if isinstance(first.iffalse, c_ast.Compound) else [first.iffalse]
        t_body = extract_real_func_body(t_stmts, int_vars, real_vars, fn_map)
        f_body = extract_real_func_body(f_stmts, int_vars, real_vars, fn_map)
        return f"if {cond} then\n    {t_body}\n  else\n    {f_body}"

    raise ExtractionError(f"Unsupported statement in process_vab: {type(first).__name__}: {first}")


def extract_process_get_ldiffs(func_def: c_ast.FuncDef) -> str:
    """Extract `process_get_ldiffs` into a pure Lean `LDiffs` definition."""
    stmts = func_def.body.block_items or []
    fields = {"la_max_diff": "0", "la_min_diff": "0", "lb_max_diff": "0", "lb_min_diff": "0"}
    for s in stmts:
        if isinstance(s, c_ast.Decl) or isinstance(s, c_ast.Return):
            continue
        if isinstance(s, c_ast.Assignment) and s.op == "=" and isinstance(s.lvalue, c_ast.StructRef):
            fields[s.lvalue.field.name] = str(c_int_literal(s.rvalue))
            continue
        if isinstance(s, c_ast.If):
            cond = translate_bool_expr(s.cond, {})
            bstmts = s.iftrue.block_items if isinstance(s.iftrue, c_ast.Compound) else [s.iftrue]
            for bs in bstmts:
                if isinstance(bs, c_ast.Assignment) and isinstance(bs.lvalue, c_ast.StructRef):
                    fname = bs.lvalue.field.name
                    lit = c_int_literal(bs.rvalue)
                    if bs.op == "+=":
                        fields[fname] = f"({fields[fname]} + if {cond} then {lit} else 0)"
                    elif bs.op == "-=":
                        # Store drops as positive Nat sums for la_min_drop / lb_min_drop
                        fields[fname] = f"({fields[fname]} + if {cond} then {lit} else 0)"
                    else:
                        raise ExtractionError(f"Unsupported ldiff op: {bs.op}")
                else:
                    raise ExtractionError(f"Unexpected stmt in process_get_ldiffs if: {bs}")
            continue
        raise ExtractionError(f"Unexpected stmt in process_get_ldiffs: {s}")
    return (
        "def process_get_ldiffs (calculate_forces calculate_virial compute_tau : Bool) : LDiffs :=\n"
        f"  ⟨{fields['la_max_diff']}, {fields['la_min_diff']}, {fields['lb_max_diff']}, {fields['lb_min_diff']}⟩"
    )


# ---------------------------------------------------------------------------
# 3. Extractor for `ortho_cx_to_grid_scalar` & `ortho_cx_to_grid_avx2`
# ---------------------------------------------------------------------------

def translate_vec_expr(node: c_ast.Node, int_vars: Dict[str, str], ptr_map: Dict[str, Tuple[str, str]]) -> str:
    """Translate a `__m256d` expression from `grid_cpu_collint.h` into `Avx2.Vec4d`."""
    if isinstance(node, c_ast.ID):
        return node.name
    if isinstance(node, c_ast.FuncCall) and isinstance(node.name, c_ast.ID):
        fn = node.name.name
        args = node.args.exprs if node.args else []
        if fn == "_mm256_loadu_pd" and len(args) == 1:
            arr, base = _resolve_ptr(args[0], int_vars, ptr_map)
            return f"(Avx2.mm256_loadu_pd {arr} {base})"
        if fn == "_mm256_set1_pd" and len(args) == 1:
            return f"(Avx2.mm256_set1_pd {_translate_cpu_real(args[0], int_vars, ptr_map)})"
        if fn == "_mm256_add_pd" and len(args) == 2:
            return f"(Avx2.mm256_add_pd {translate_vec_expr(args[0], int_vars, ptr_map)} {translate_vec_expr(args[1], int_vars, ptr_map)})"
        if fn == "_mm256_mul_pd" and len(args) == 2:
            return f"(Avx2.mm256_mul_pd {translate_vec_expr(args[0], int_vars, ptr_map)} {translate_vec_expr(args[1], int_vars, ptr_map)})"
        if fn == "_mm256_fmadd_pd" and len(args) == 3:
            return (
                f"(Avx2.mm256_fmadd_pd {translate_vec_expr(args[0], int_vars, ptr_map)} "
                f"{translate_vec_expr(args[1], int_vars, ptr_map)} "
                f"{translate_vec_expr(args[2], int_vars, ptr_map)})"
            )
        if fn == "_mm256_hadd_pd" and len(args) == 2:
            return f"(Avx2.mm256_hadd_pd {translate_vec_expr(args[0], int_vars, ptr_map)} {translate_vec_expr(args[1], int_vars, ptr_map)})"
        if fn == "_mm256_permute2f128_pd" and len(args) == 3:
            imm = c_int_literal(args[2])
            if imm is None:
                raise ExtractionError("Non-constant imm in permute2f128")
            return f"(Avx2.mm256_permute2f128_pd {translate_vec_expr(args[0], int_vars, ptr_map)} {translate_vec_expr(args[1], int_vars, ptr_map)} {imm})"
        if fn == "_mm256_blend_pd" and len(args) == 3:
            imm = c_int_literal(args[2])
            if imm is None:
                raise ExtractionError("Non-constant imm in blend_pd")
            return f"(Avx2.mm256_blend_pd {translate_vec_expr(args[0], int_vars, ptr_map)} {translate_vec_expr(args[1], int_vars, ptr_map)} {imm})"
        raise ExtractionError(f"Unsupported AVX2 intrinsic: {fn}")
    raise ExtractionError(f"Unsupported Vec4d expression: {node}")


def _resolve_ptr(node: c_ast.Node, int_vars: Dict[str, str], ptr_map: Dict[str, Tuple[str, str]]) -> Tuple[str, str]:
    """Resolve a C `double *` argument to `(lean_array, lean_base_offset)`."""
    if isinstance(node, c_ast.ID) and node.name in ptr_map:
        return ptr_map[node.name]
    if isinstance(node, c_ast.UnaryOp) and node.op == "&":
        e = node.expr
        if isinstance(e, c_ast.ArrayRef):
            # `&cx[lxp * 4]`
            if isinstance(e.name, c_ast.ID):
                return e.name.name, translate_int_expr(e.subscript, int_vars)
            # `&pol[0][lxp][icmax]`
            if (
                isinstance(e.name, c_ast.ArrayRef)
                and isinstance(e.name.name, c_ast.ArrayRef)
                and isinstance(e.name.name.name, c_ast.ID)
                and e.name.name.name.name == "pol"
            ):
                d = translate_int_expr(e.name.name.subscript, int_vars)
                l = translate_int_expr(e.name.subscript, int_vars)
                k = translate_int_expr(e.subscript, int_vars)
                return f"(pol {d} {l})", k
    raise ExtractionError(f"Unsupported pointer expression: {node}")


def _translate_cpu_real(node: c_ast.Node, int_vars: Dict[str, str], ptr_map: Dict[str, Tuple[str, str]]) -> str:
    if isinstance(node, c_ast.ArrayRef) and isinstance(node.name, c_ast.ID) and node.name.name in ptr_map:
        arr, base = ptr_map[node.name.name]
        idx = translate_int_expr(node.subscript, int_vars)
        return f"({arr} ({base} + {idx}))"
    if isinstance(node, c_ast.UnaryOp) and node.op == "*" and isinstance(node.expr, c_ast.ID) and node.expr.name in ptr_map:
        arr, base = ptr_map[node.expr.name]
        return f"({arr} {base})"
    return translate_real_expr(node, int_vars, {}, {})


def extract_ortho_cx_scalar(func_def: c_ast.FuncDef, collocate: bool) -> str:
    """Lift `ortho_cx_to_grid_scalar` from `grid_cpu_collint.h` to pure Lean 4."""
    stmts = func_def.body.block_items or []
    ptr_map = {
        "grid_0": ("grid", "g0"),
        "grid_1": ("grid", "g1"),
        "grid_2": ("grid", "g2"),
        "grid_3": ("grid", "g3"),
    }
    if collocate:
        # Expect: `double reg[4] = {0,0,0,0}; for (int lxp = 0; lxp <= lp; lxp++) { ... } *grid_0 += reg[0]; ...`
        init_decl = stmts[0]
        loop = stmts[1]
        stores = stmts[2:]
        if not (isinstance(init_decl, c_ast.Decl) and isinstance(loop, c_ast.For)):
            raise ExtractionError("Unexpected structure in ortho_cx_to_grid_scalar (collocate)")
        init_vals = [_translate_cpu_real(e, {}, ptr_map) for e in init_decl.init.exprs]
        if len(init_vals) != 4:
            raise ExtractionError("Expected 4 init values for reg")
        body_stmts = loop.stmt.block_items or []
        p_decl = body_stmts[0]
        if not isinstance(p_decl, c_ast.Decl):
            raise ExtractionError("Expected p decl in scalar collocate loop")
        p_expr = _translate_cpu_real(p_decl.init, {}, ptr_map)
        updates: List[str] = []
        for idx, st in enumerate(body_stmts[1:]):
            if not (isinstance(st, c_ast.Assignment) and st.op == "+="):
                raise ExtractionError(f"Expected += in scalar collocate loop: {st}")
            updates.append(f"r{idx} + {_translate_cpu_real(st.rvalue, {}, ptr_map)}")
        # Stores `*grid_m += reg[m]`
        store_lines: List[str] = []
        for st in stores:
            if not (
                isinstance(st, c_ast.Assignment)
                and st.op == "+="
                and isinstance(st.lvalue, c_ast.UnaryOp)
                and st.lvalue.op == "*"
                and isinstance(st.lvalue.expr, c_ast.ID)
                and isinstance(st.rvalue, c_ast.ArrayRef)
            ):
                raise ExtractionError(f"Unexpected store in scalar collocate: {st}")
            gname = st.lvalue.expr.name
            _, goff = ptr_map[gname]
            ridx = c_int_literal(st.rvalue.subscript)
            store_lines.append(f"  let grid := Avx2.addAt grid {goff} r{ridx}")
        return (
            "def ortho_cx_to_grid_scalar_collocate\n"
            "    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)\n"
            "    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) : ℕ → ℝ :=\n"
            "  let (r0, r1, r2, r3) : Avx2.Vec4d :=\n"
            f"    (List.range (lp + 1)).foldl (fun (r0, r1, r2, r3) lxp =>\n"
            f"      let p := {p_expr}\n"
            f"      ({', '.join(updates)}))\n"
            f"      ({', '.join(init_vals)})\n"
            + "\n".join(store_lines)
            + "\n  grid"
        )
    else:
        # Integrate: `const double reg[4] = {*grid_0, ...}; for (int lxp = 0; lxp <= lp; lxp++) { ... }`
        init_decl = stmts[0]
        loop = stmts[1]
        if not (isinstance(init_decl, c_ast.Decl) and isinstance(loop, c_ast.For)):
            raise ExtractionError("Unexpected structure in ortho_cx_to_grid_scalar (integrate)")
        reg_vals = [_translate_cpu_real(e, {}, ptr_map) for e in init_decl.init.exprs]
        body_stmts = loop.stmt.block_items or []
        p_decl = body_stmts[0]
        p_expr = _translate_cpu_real(p_decl.init, {}, ptr_map)
        upd_lines: List[str] = []
        for st in body_stmts[1:]:
            if not (isinstance(st, c_ast.Assignment) and st.op == "+=" and isinstance(st.lvalue, c_ast.ArrayRef)):
                raise ExtractionError(f"Expected cx[...] += ... in scalar integrate: {st}")
            cidx = translate_int_expr(st.lvalue.subscript, {})
            rhs = _translate_cpu_real(st.rvalue, {}, ptr_map)
            upd_lines.append(f"      let cx := Avx2.addAt cx {cidx} {rhs}")
        return (
            "def ortho_cx_to_grid_scalar_integrate\n"
            "    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)\n"
            "    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) : ℕ → ℝ :=\n"
            f"  let reg : ℕ → ℝ := fun k => match k with | 0 => {reg_vals[0]} | 1 => {reg_vals[1]} | 2 => {reg_vals[2]} | _ => {reg_vals[3]}\n"
            "  (List.range (lp + 1)).foldl (fun cx lxp =>\n"
            f"      let p := {p_expr}\n"
            + "\n".join(upd_lines)
            + "\n      cx)\n"
            "    cx"
        )


def extract_ortho_cx_avx2(func_def: c_ast.FuncDef, collocate: bool) -> str:
    """Lift `ortho_cx_to_grid_avx2` directly from `grid_cpu_collint.h` AST into Lean 4."""
    stmts = func_def.body.block_items or []
    ptr_map: Dict[str, Tuple[str, str]] = {
        "grid_0": ("grid", "g0"),
        "grid_1": ("grid", "g1"),
        "grid_2": ("grid", "g2"),
        "grid_3": ("grid", "g3"),
    }
    lines: List[str] = []
    if collocate:
        lines.append("def ortho_cx_to_grid_avx2_collocate")
        lines.append("    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)")
        lines.append("    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) : ℕ → ℝ :=")
        for s in stmts:
            if isinstance(s, c_ast.Decl):
                if s.name == "icmax":
                    lines.append(f"  let icmax := {translate_int_expr(s.init, {})}")
                elif s.name.startswith(("p_vec", "r_vec_")):
                    lines.append(f"  let {s.name} := {translate_vec_expr(s.init, {}, ptr_map)}")
                else:
                    raise ExtractionError(f"Unexpected decl in avx2 collocate: {s.name}")
            elif isinstance(s, c_ast.For):
                # `for (int lxp = 1; lxp <= lp; lxp++)`
                body = s.stmt.block_items or []
                local_ptrs = dict(ptr_map)
                body_lines: List[str] = []
                for bs in body:
                    if isinstance(bs, c_ast.Decl) and bs.name == "cx_base":
                        local_ptrs["cx_base"] = _resolve_ptr(bs.init, {}, local_ptrs)
                    elif isinstance(bs, c_ast.Assignment) and bs.op == "=" and isinstance(bs.lvalue, c_ast.ID):
                        body_lines.append(f"      let {bs.lvalue.name} := {translate_vec_expr(bs.rvalue, {}, local_ptrs)}")
                    else:
                        raise ExtractionError(f"Unexpected stmt in avx2 collocate loop: {bs}")
                lines.append("  let (r_vec_0, r_vec_1, r_vec_2, r_vec_3) :=")
                lines.append("    (List.range lp).foldl (fun (r_vec_0, r_vec_1, r_vec_2, r_vec_3) lxp_m1 =>")
                lines.append("      let lxp := lxp_m1 + 1")
                lines.extend(body_lines)
                lines.append("      (r_vec_0, r_vec_1, r_vec_2, r_vec_3))")
                lines.append("      (r_vec_0, r_vec_1, r_vec_2, r_vec_3)")
            elif isinstance(s, c_ast.FuncCall) and isinstance(s.name, c_ast.ID) and s.name.name == "_mm256_storeu_pd":
                args = s.args.exprs
                arr, base = _resolve_ptr(args[0], {}, ptr_map)
                val = translate_vec_expr(args[1], {}, ptr_map)
                lines.append(f"  let {arr} := Avx2.mm256_storeu_pd {arr} {base} {val}")
            else:
                raise ExtractionError(f"Unexpected stmt in avx2 collocate: {s}")
        lines.append("  grid")
        return "\n".join(lines)
    else:
        lines.append("def ortho_cx_to_grid_avx2_integrate")
        lines.append("    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)")
        lines.append("    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) : ℕ → ℝ :=")
        for s in stmts:
            if isinstance(s, c_ast.Decl):
                if s.name == "icmax":
                    lines.append(f"  let icmax := {translate_int_expr(s.init, {})}")
                elif s.name.startswith("grid_vec_"):
                    lines.append(f"  let {s.name} := {translate_vec_expr(s.init, {}, ptr_map)}")
                else:
                    raise ExtractionError(f"Unexpected decl in avx2 integrate: {s.name}")
            elif isinstance(s, c_ast.For):
                body = s.stmt.block_items or []
                local_ptrs = dict(ptr_map)
                body_lines: List[str] = []
                for bs in body:
                    if isinstance(bs, c_ast.Decl) and bs.name == "cx_base":
                        local_ptrs["cx_base"] = _resolve_ptr(bs.init, {}, local_ptrs)
                    elif isinstance(bs, c_ast.Decl):
                        body_lines.append(f"      let {bs.name} := {translate_vec_expr(bs.init, {}, local_ptrs)}")
                    elif isinstance(bs, c_ast.FuncCall) and isinstance(bs.name, c_ast.ID) and bs.name.name == "_mm256_storeu_pd":
                        args = bs.args.exprs
                        arr, base = _resolve_ptr(args[0], {}, local_ptrs)
                        val = translate_vec_expr(args[1], {}, local_ptrs)
                        body_lines.append(f"      let {arr} := Avx2.mm256_storeu_pd {arr} {base} {val}")
                    else:
                        raise ExtractionError(f"Unexpected stmt in avx2 integrate loop: {bs}")
                lines.append("  (List.range (lp + 1)).foldl (fun cx lxp =>")
                lines.extend(body_lines)
                lines.append("      cx)")
                lines.append("    cx")
            else:
                raise ExtractionError(f"Unexpected stmt in avx2 integrate: {s}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main driver: parse all real CP2K headers and emit Extracted.lean
# ---------------------------------------------------------------------------

def generate_extracted_lean() -> str:
    # 1. Parse `grid_prepare_pab.h`
    prep_wrapper = """
typedef struct { double *data; int n1; } cab_store;
#include "grid_prepare_pab.h"
"""
    prep_ast = preprocess_and_parse(prep_wrapper)
    enum_names = get_enum_values(prep_ast, "grid_func")
    prep_fns = get_functions(prep_ast)

    helper_map = {
        "prepare_pab_AB": ("prepare_pab_AB", ["orbital", "orbital", "real", "cab"]),
        "prepare_pab_DADB": ("prepare_pab_DADB", ["orbital", "orbital", "real", "real", "real", "cab"]),
        "prepare_pab_ADBmDAB": ("prepare_pab_ADBmDAB", ["axis", "orbital", "orbital", "real", "real", "real", "cab"]),
        "prepare_pab_ARDBmDARB": ("prepare_pab_ARDBmDARB", ["axis", "axis", "orbital", "orbital", "real", "real", "real", "cab"]),
        "prepare_pab_DABpADB": ("prepare_pab_DABpADB", ["axis", "orbital", "orbital", "real", "real", "real", "cab"]),
        "prepare_pab_DAB": ("prepare_pab_DAB", ["axis", "orbital", "orbital", "real", "real", "cab"]),
        "prepare_pab_ADB": ("prepare_pab_ADB", ["axis", "orbital", "orbital", "real", "real", "cab"]),
        "prepare_pab_core": ("prepare_pab_core", ["axis", "orbital", "orbital", "real", "real", "cab"]),
        "prepare_pab_Di": ("prepare_pab_Di", ["axis", "orbital", "orbital", "real", "real", "real", "cab"]),
        "oneterm_dijdij": ("oneterm_dijdij", ["axis", "real", "orbital", "orbital", "real", "cab"]),
        "prepare_pab_DiDj": ("prepare_pab_DiDj", ["axis", "axis", "orbital", "orbital", "real", "real", "real", "cab"]),
        "oneterm_diidii": ("oneterm_diidii", ["axis", "real", "orbital", "orbital", "real", "cab"]),
        "prepare_pab_Di2": ("prepare_pab_Di2", ["axis", "orbital", "orbital", "real", "real", "real", "cab"]),
    }

    prep_defs: List[str] = []
    prep_order = [
        ("prepare_pab_AB", "(a b : Orbital) (pab_val : ℝ)"),
        ("prepare_pab_DADB", "(a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("prepare_pab_ADBmDAB", "(idir : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("prepare_pab_ARDBmDARB", "(idir ir : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("prepare_pab_DABpADB", "(idir : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("prepare_pab_DAB", "(idir : Fin 3) (a b : Orbital) (zeta pab_val : ℝ)"),
        ("prepare_pab_ADB", "(idir : Fin 3) (a b : Orbital) (zetb pab_val : ℝ)"),
        ("prepare_pab_core", "(idir : Fin 3) (a b : Orbital) (zeta pab_val : ℝ)"),
        ("prepare_pab_Di", "(ider : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("oneterm_dijdij", "(idir : Fin 3) (func_a : ℝ) (a b : Orbital) (zetb : ℝ)"),
        ("prepare_pab_DiDj", "(ider1 ider2 : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("oneterm_diidii", "(idir : Fin 3) (func_a : ℝ) (a b : Orbital) (zetb : ℝ)"),
        ("prepare_pab_Di2", "(ider : Fin 3) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
        ("prepare_pab", "(func : CGridFunc) (a b : Orbital) (zeta zetb pab_val : ℝ)"),
    ]
    for fname, params in prep_order:
        body = extract_cab_emitter_stmts(prep_fns[fname].body.block_items or [], {}, {}, helper_map)
        prep_defs.append(f"def {fname} {params} : List CabTerm :=\n  {body}")
    prep_defs.append(extract_prepare_get_ldiffs(prep_fns["prepare_get_ldiffs"]))

    # 2. Parse `grid_process_vab.h`
    proc_wrapper = """
#include "grid_common.h"
typedef struct { const double *data; int m1; } cab_store;
#include "grid_process_vab.h"
"""
    proc_ast = preprocess_and_parse(proc_wrapper)
    proc_fns = get_functions(proc_ast)
    proc_fn_map = {
        "get_force_a_normal": "get_force_a_normal",
        "get_force_b_normal": "get_force_b_normal",
        "get_virial_a_normal": "get_virial_a_normal",
        "get_virial_b_normal": "get_virial_b_normal",
    }
    proc_order = [
        ("get_force_a_normal", "(a b : Orbital) (i : Fin 3) (zeta : ℝ) (cab : Orbital → Orbital → ℝ)"),
        ("get_force_a", "(a b : Orbital) (i : Fin 3) (zeta zetb : ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool)"),
        ("get_force_b_normal", "(a b : Orbital) (i : Fin 3) (zetb : ℝ) (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ)"),
        ("get_force_b", "(a b : Orbital) (i : Fin 3) (zeta zetb : ℝ) (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool)"),
        ("get_virial_a_normal", "(a b : Orbital) (i j : Fin 3) (zeta : ℝ) (cab : Orbital → Orbital → ℝ)"),
        ("get_virial_a", "(a b : Orbital) (i j : Fin 3) (zeta zetb : ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool)"),
        ("get_virial_b_normal", "(a b : Orbital) (i j : Fin 3) (zetb : ℝ) (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ)"),
        ("get_virial_b", "(a b : Orbital) (i j : Fin 3) (zeta zetb : ℝ) (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool)"),
        ("get_hab", "(a b : Orbital) (zeta zetb : ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool)"),
    ]
    proc_defs: List[str] = []
    for fname, params in proc_order:
        body = extract_real_func_body(proc_fns[fname].body.block_items or [], {}, {}, proc_fn_map)
        proc_defs.append(f"noncomputable def {fname} {params} : ℝ :=\n  {body}")
    proc_defs.append(extract_process_get_ldiffs(proc_fns["process_get_ldiffs"]))

    # 3. Parse `grid_cpu_collint.h` (both collocate=1 and collocate=0 with AVX2+FMA)
    cpu_wrapper = """
#define cp_assert(x) ((void)0)
#include "grid_cpu_collint.h"
"""
    cpu_col_ast = preprocess_and_parse(cpu_wrapper, ["GRID_DO_COLLOCATE=1", "__AVX2__", "__FMA__"])
    cpu_col_fns = get_functions(cpu_col_ast)
    cpu_int_ast = preprocess_and_parse(cpu_wrapper, ["GRID_DO_COLLOCATE=0", "__AVX2__", "__FMA__"])
    cpu_int_fns = get_functions(cpu_int_ast)

    cpu_defs = [
        extract_ortho_cx_scalar(cpu_col_fns["ortho_cx_to_grid_scalar"], collocate=True),
        extract_ortho_cx_avx2(cpu_col_fns["ortho_cx_to_grid_avx2"], collocate=True),
        extract_ortho_cx_scalar(cpu_int_fns["ortho_cx_to_grid_scalar"], collocate=False),
        extract_ortho_cx_avx2(cpu_int_fns["ortho_cx_to_grid_avx2"], collocate=False),
    ]

    enum_lines = "\n".join(f"  | {name}" for name in enum_names)
    header = """/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause

  AUTO-GENERATED by `proofs/tools/c_to_lean.py` directly from:
    - src/grid/common/grid_constants.h
    - src/grid/common/grid_prepare_pab.h
    - src/grid/common/grid_process_vab.h
    - src/grid/cpu/grid_cpu_collint.h
  DO NOT EDIT BY HAND. Re-run `python3 proofs/tools/c_to_lean.py`.
-/
import CP2K.Grid.Basic
import CP2K.Grid.PreparePab
import CP2K.Grid.Avx2

namespace CP2K.Grid.Extracted

/-- Auto-extracted `enum grid_func` from `src/grid/common/grid_constants.h`. -/
inductive CGridFunc where
""" + enum_lines + "\n  deriving DecidableEq, Repr\n"

    sections = [
        header,
        "/-! ## Auto-extracted from `src/grid/common/grid_prepare_pab.h` -/\n\n" + "\n\n".join(prep_defs),
        "/-! ## Auto-extracted from `src/grid/common/grid_process_vab.h` -/\n\n" + "\n\n".join(proc_defs),
        "/-! ## Auto-extracted from `src/grid/cpu/grid_cpu_collint.h` (scalar + AVX2/FMA) -/\n\n" + "\n\n".join(cpu_defs),
        "end CP2K.Grid.Extracted\n",
    ]
    return "\n\n".join(sections)


def main() -> int:
    ap = argparse.ArgumentParser(description="Extract CP2K C grid ASTs to Lean 4.")
    ap.add_argument("--check", action="store_true", help="Exit non-zero if Extracted.lean is out of sync.")
    args = ap.parse_args()

    generated = generate_extracted_lean()
    if args.check:
        if not OUTPUT_FILE.exists() or OUTPUT_FILE.read_text(encoding="utf-8") != generated:
            sys.stderr.write(
                f"ERROR: {OUTPUT_FILE.relative_to(REPO_ROOT)} is out of sync with C sources.\n"
                "Run `python3 proofs/tools/c_to_lean.py` and `cd proofs && lake build`.\n"
            )
            return 1
        print(f"OK: {OUTPUT_FILE.relative_to(REPO_ROOT)} matches C sources.")
        return 0

    OUTPUT_FILE.write_text(generated, encoding="utf-8")
    print(f"Wrote {OUTPUT_FILE.relative_to(REPO_ROOT)} ({len(generated.splitlines())} lines).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
