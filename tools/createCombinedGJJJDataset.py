#!/usr/bin/env python3
"""
Create a combined Run3 MC dataset file list containing both GJ and JJ samples.

The analysis reads a text file of ROOT paths into a TChain. This tool merges
the two input lists into one list that can be used as a new dataset path.
It also prints QA so the merged sample can be validated quickly.
"""

from __future__ import annotations

import argparse
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


def _resolve_input_list(path_str: str, trainconfig: str) -> Path:
    path = Path(path_str).expanduser().resolve()
    if path.is_dir():
        return path / f"InputFiles_GammaIsoTree_{trainconfig}.txt"
    return path


def _read_list_file(path: Path) -> list[str]:
    if not path.exists():
        raise FileNotFoundError(f"Input list does not exist: {path}")
    lines = [line.strip() for line in path.read_text().splitlines()]
    return [line for line in lines if line]


def _count_duplicates(paths: list[str]) -> int:
    return len(paths) - len(set(paths))


def _format_pct(num: float) -> str:
    return f"{100.0 * num:.3f}%"


def _interleave(a: list[str], b: list[str]) -> list[str]:
    out: list[str] = []
    max_len = max(len(a), len(b))
    for i in range(max_len):
        if i < len(a):
            out.append(a[i])
        if i < len(b):
            out.append(b[i])
    return out


@dataclass
class WeightStats:
    files_ok: int = 0
    files_failed: int = 0
    events: int = 0
    sum_w: float = 0.0
    sum_w2: float = 0.0
    min_w: float = float("inf")
    max_w: float = float("-inf")
    n_zero: int = 0
    n_negative: int = 0
    n_multi_assigned: int = 0
    has_multi_assigned: bool = False

    def update(self, weights, multiple_assigned=None) -> None:
        import numpy as np

        if weights.size == 0:
            return
        self.events += int(weights.size)
        self.sum_w += float(np.sum(weights))
        self.sum_w2 += float(np.sum(weights * weights))
        self.min_w = min(self.min_w, float(np.min(weights)))
        self.max_w = max(self.max_w, float(np.max(weights)))
        self.n_zero += int(np.sum(weights == 0))
        self.n_negative += int(np.sum(weights < 0))
        if multiple_assigned is not None:
            self.has_multi_assigned = True
            self.n_multi_assigned += int(np.sum(multiple_assigned.astype(bool)))

    @property
    def mean_w(self) -> float:
        return self.sum_w / self.events if self.events else 0.0

    @property
    def neff(self) -> float:
        return (self.sum_w * self.sum_w / self.sum_w2) if self.sum_w2 > 0 else 0.0


def _compute_weight_qa(
    paths: list[str],
    tree_name: str,
    weight_branch: str,
    multi_assigned_branch: str,
) -> WeightStats:
    import uproot

    stats = WeightStats()
    for path in paths:
        try:
            with uproot.open(path) as f:
                if tree_name not in f:
                    stats.files_failed += 1
                    continue
                t = f[tree_name]
                if weight_branch not in t:
                    stats.files_failed += 1
                    continue
                w = t[weight_branch].array(library="np")
                m = None
                if multi_assigned_branch and multi_assigned_branch in t:
                    m = t[multi_assigned_branch].array(library="np")
                stats.update(w, m)
                stats.files_ok += 1
        except Exception:
            stats.files_failed += 1
    return stats


def _qa_lines_for_sample(label: str, stats: WeightStats) -> list[str]:
    lines = [
        f"[{label}] files ok/failed: {stats.files_ok}/{stats.files_failed}",
        f"[{label}] events: {stats.events}",
        f"[{label}] weight min/max: {stats.min_w:.6e} / {stats.max_w:.6e}" if stats.events else f"[{label}] weight min/max: n/a",
        f"[{label}] weight mean: {stats.mean_w:.6e}",
        f"[{label}] sum(w): {stats.sum_w:.6f}",
        f"[{label}] sum(w^2): {stats.sum_w2:.6f}",
        f"[{label}] effective N = (sum w)^2/sum(w^2): {stats.neff:.3f}",
        f"[{label}] zero weights: {stats.n_zero}",
        f"[{label}] negative weights: {stats.n_negative}",
    ]
    if stats.has_multi_assigned and stats.events > 0:
        frac = stats.n_multi_assigned / stats.events
        lines.append(
            f"[{label}] multi-assigned events: {stats.n_multi_assigned} ({_format_pct(frac)})"
        )
    return lines


def _optional_import_uproot() -> Optional[Exception]:
    try:
        import uproot  # noqa: F401
        return None
    except Exception as exc:
        return exc


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create a combined GJ+JJ InputFiles list for Run3 analysis."
    )
    parser.add_argument(
        "--gj",
        required=True,
        help="Path to GJ list file OR converted directory containing InputFiles_GammaIsoTree_<trainconfig>.txt",
    )
    parser.add_argument(
        "--jj",
        required=True,
        help="Path to JJ list file OR converted directory containing InputFiles_GammaIsoTree_<trainconfig>.txt",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Output directory for the combined dataset list file",
    )
    parser.add_argument(
        "--trainconfig",
        default="Run3",
        help="Trainconfig suffix used in InputFiles_GammaIsoTree_<trainconfig>.txt (default: Run3)",
    )
    parser.add_argument(
        "--mode",
        choices=["concat", "interleave", "shuffle"],
        default="interleave",
        help="How to merge the two lists (default: interleave)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=12345,
        help="Random seed used only in shuffle mode (default: 12345)",
    )
    parser.add_argument(
        "--check-files-exist",
        action="store_true",
        help="Check that every ROOT file in the merged list exists on disk",
    )
    parser.add_argument(
        "--allow-overlap",
        action="store_true",
        help="Allow the same ROOT file path to appear in both GJ and JJ lists",
    )
    parser.add_argument(
        "--qa",
        choices=["none", "basic", "full"],
        default="full",
        help="QA level. full reads weights from ROOT files when possible (default: full)",
    )
    parser.add_argument(
        "--tree-name",
        default="eventTree",
        help="Tree name used for full QA (default: eventTree)",
    )
    parser.add_argument(
        "--weight-branch",
        default="mc_event_weight",
        help="Weight branch for full QA (default: mc_event_weight)",
    )
    parser.add_argument(
        "--multi-assigned-branch",
        default="mc_event_ismultipleassigned",
        help="Optional branch for split-event QA (default: mc_event_ismultipleassigned)",
    )
    parser.add_argument(
        "--qa-report",
        default="CombinedSample_QA.txt",
        help="QA report filename written into output directory (default: CombinedSample_QA.txt)",
    )
    args = parser.parse_args()

    gj_list_path = _resolve_input_list(args.gj, args.trainconfig)
    jj_list_path = _resolve_input_list(args.jj, args.trainconfig)

    gj_files = _read_list_file(gj_list_path)
    jj_files = _read_list_file(jj_list_path)

    if args.mode == "concat":
        combined = gj_files + jj_files
    elif args.mode == "shuffle":
        combined = gj_files + jj_files
        rng = random.Random(args.seed)
        rng.shuffle(combined)
    else:
        combined = _interleave(gj_files, jj_files)

    gj_set = set(gj_files)
    jj_set = set(jj_files)
    overlap = gj_set.intersection(jj_set)
    if overlap and not args.allow_overlap:
        preview = "\n".join(sorted(overlap)[:10])
        raise RuntimeError(
            "The same file appears in both GJ and JJ inputs. "
            "This would double-count events.\n"
            f"Overlap count: {len(overlap)}\n{preview}\n"
            "If this is intentional, rerun with --allow-overlap."
        )

    if args.check_files_exist:
        missing = [p for p in combined if not Path(p).exists()]
        if missing:
            preview = "\n".join(missing[:10])
            raise FileNotFoundError(
                "Some files listed in the merged dataset do not exist.\n"
                f"Missing ({len(missing)} total):\n{preview}"
            )

    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    output_list = output_dir / f"InputFiles_GammaIsoTree_{args.trainconfig}.txt"
    output_list.write_text("\n".join(combined) + "\n")

    lines: list[str] = []
    lines.append("=== Combined Dataset QA ===")
    lines.append(f"output list: {output_list}")
    lines.append(f"merge mode: {args.mode}")
    if args.mode == "shuffle":
        lines.append(f"shuffle seed: {args.seed}")
    lines.append(f"GJ input list: {gj_list_path}")
    lines.append(f"JJ input list: {jj_list_path}")

    n_gj = len(gj_files)
    n_jj = len(jj_files)
    ratio = (n_gj / n_jj) if n_jj else float("inf")
    lines.append(f"GJ files: {n_gj}")
    lines.append(f"JJ files: {n_jj}")
    lines.append(f"Total files in merged list: {len(combined)}")
    lines.append(
        f"GJ/JJ file ratio: {ratio:.6f}" if n_jj else "GJ/JJ file ratio: inf (JJ has 0 files)"
    )
    lines.append(f"Duplicate paths inside GJ list: {_count_duplicates(gj_files)}")
    lines.append(f"Duplicate paths inside JJ list: {_count_duplicates(jj_files)}")
    lines.append(f"Duplicate paths in merged list: {_count_duplicates(combined)}")
    lines.append(f"Overlap paths between GJ and JJ lists: {len(overlap)}")

    if args.qa in ("basic", "full"):
        missing_gj = sum(0 if Path(p).exists() else 1 for p in gj_files)
        missing_jj = sum(0 if Path(p).exists() else 1 for p in jj_files)
        lines.append(f"Missing files in GJ list: {missing_gj}")
        lines.append(f"Missing files in JJ list: {missing_jj}")

    if args.qa == "full":
        import_error = _optional_import_uproot()
        if import_error is not None:
            lines.append("Full QA skipped: Python package 'uproot' not available.")
            lines.append(f"Import error: {import_error}")
        else:
            gj_stats = _compute_weight_qa(
                gj_files,
                tree_name=args.tree_name,
                weight_branch=args.weight_branch,
                multi_assigned_branch=args.multi_assigned_branch,
            )
            jj_stats = _compute_weight_qa(
                jj_files,
                tree_name=args.tree_name,
                weight_branch=args.weight_branch,
                multi_assigned_branch=args.multi_assigned_branch,
            )
            lines.extend(_qa_lines_for_sample("GJ", gj_stats))
            lines.extend(_qa_lines_for_sample("JJ", jj_stats))
            sum_w_total = gj_stats.sum_w + jj_stats.sum_w
            if sum_w_total > 0:
                lines.append(
                    f"Weighted contribution fraction GJ: {_format_pct(gj_stats.sum_w / sum_w_total)}"
                )
                lines.append(
                    f"Weighted contribution fraction JJ: {_format_pct(jj_stats.sum_w / sum_w_total)}"
                )
            lines.append(
                "Interpretation: different event counts are acceptable if weight conventions "
                "are identical across GJ and JJ."
            )

    report_path = output_dir / args.qa_report
    report_path.write_text("\n".join(lines) + "\n")

    for line in lines:
        print(line)
    print(
        f"QA report written to: {report_path}\n"
        "Tip: keep this report with your merged list for reproducibility."
    )


if __name__ == "__main__":
    main()
