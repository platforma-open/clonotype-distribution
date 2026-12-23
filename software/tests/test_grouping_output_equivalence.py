"""Verify that grouping changes preserve every CSV exported by the CLI."""

import sys
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from polars.testing import assert_frame_equal

import compartment_analysis as analysis


def reference_metrics(
    wide: pl.DataFrame,
    categories: list[str],
    presence_threshold: float,
    index_cols: list[str],
) -> pl.DataFrame:
    """Original inline reductions, retained as an independent regression reference."""

    missing = [c for c in categories if c not in wide.columns]
    if missing:
        wide = wide.with_columns(*[pl.lit(0.0).alias(c) for c in missing])

    total = pl.sum_horizontal(*[pl.col(c) for c in categories])

    n_nonzero = pl.sum_horizontal(*[pl.when(pl.col(c) > 0).then(1).otherwise(0) for c in categories])

    h_terms = [
        pl.when(pl.col(c) > 0).then(-(pl.col(c) / total) * (pl.col(c) / total).log(base=2)).otherwise(0.0)
        for c in categories
    ]
    h_expr = pl.sum_horizontal(*h_terms)

    ri_expr = (
        pl.when(n_nonzero == 0)
        .then(pl.lit(float("nan")))
        .when(n_nonzero == 1)
        .then(pl.lit(1.0))
        .otherwise(1.0 - h_expr / n_nonzero.cast(pl.Float64).log(base=2))
    )

    max_val = pl.max_horizontal(*[pl.col(c) for c in categories])
    dominant_expr = pl.lit(None).cast(pl.String)
    for c in sorted(categories, reverse=True):
        dominant_expr = pl.when(pl.col(c) == max_val).then(pl.lit(c)).otherwise(dominant_expr)
    dominant_expr = pl.when(max_val > 0).then(dominant_expr).otherwise(pl.lit(None).cast(pl.String))

    breadth_expr = pl.sum_horizontal(
        *[pl.when(pl.col(c) > presence_threshold).then(1).otherwise(0) for c in categories]
    ).cast(pl.Int64)

    return wide.select(
        *index_cols,
        ri_expr.alias("ri"),
        dominant_expr.alias("dominant"),
        breadth_expr.alias("breadth"),
    )


@pytest.mark.parametrize("normalization", ["relative-frequency", "clr"])
@pytest.mark.parametrize("mode,with_subjects", [("population", False), ("population", True), ("intra-subject", True)])
def test_grouping_csv_equivalence(tmp_path, monkeypatch, normalization, mode, with_subjects):
    # Identical subject profiles keep the upstream reductions stable. The group
    # names also exercise possible collisions with temporary reduction columns.
    source = tmp_path / "input.csv"
    source.write_text(
        "sampleId,elementId,abundance,subject,grouping,timepoint\n"
        "s1,x,7,A,total,t1\n"
        "s1,y,1,A,total,t1\n"
        "s2,x,3,A,maximum,t2\n"
        "s2,y,5,A,maximum,t2\n"
        "s3,x,7,B,total,t1\n"
        "s3,y,1,B,total,t1\n"
        "s4,x,3,B,maximum,t2\n"
        "s4,y,5,B,maximum,t2\n"
    )
    args = [
        "compartment_analysis",
        str(source),
        "--has-grouping",
        "--normalization",
        normalization,
        "--calculation-mode",
        mode,
        "--presence-threshold",
        "0.125",
        "--top-n",
        "1",
    ]
    expected = {"main", "grouping", "heatmap"}
    if with_subjects:
        args.extend(["--has-subject", "--has-timepoint", "--timepoint-order", '["t1","t2"]'])
        expected.update({"prevalence", "prevalence_histogram", "temporal", "temporal_line"})
        if mode == "intra-subject":
            expected.add("per_subject")

    def run(folder):
        folder.mkdir()
        monkeypatch.setattr(sys, "argv", [*args, "--output-prefix", str(folder / "result")])
        analysis.main()
        assert {p.name for p in folder.iterdir()} == {f"result_{name}.csv" for name in expected}

    actual = tmp_path / "actual"
    original = tmp_path / "original"
    run(actual)
    monkeypatch.setattr(analysis, "_grouping_metrics_from_wide", reference_metrics)
    run(original)
    for path in original.iterdir():
        assert (actual / path.name).read_bytes() == path.read_bytes(), path.name

    # The intra-subject case writes all eight tables. Freeze the CLI outputs
    # from b95f058 before the pivot change, allowing only float roundoff across platforms.
    if mode == "intra-subject":
        golden = Path(__file__).parent / "golden" / "grouping" / normalization
        assert {p.name for p in golden.iterdir()} == {p.name for p in actual.iterdir()}
        for path in golden.iterdir():
            assert_frame_equal(pl.read_csv(actual / path.name), pl.read_csv(path), abs_tol=1e-14, rel_tol=0)


def test_edge_cases_and_top_n_tie():
    wide = pl.DataFrame(
        {
            "elementId": ["zero", "single", "b", "a", "cancel", "negative", "nan"],
            "total": [0.0, 1.0, 0.125, 0.125, 1.0, -1.0, float("nan")],
            "maximum": [0.0, 0.0, 0.125, 0.125, -1.0, -2.0, 0.0],
        }
    )
    args = wide, ["maximum", "missing", "total"], 0.125, ["elementId"]
    actual = analysis._grouping_metrics_from_wide(*args)
    expected = reference_metrics(*args)
    assert_frame_equal(actual, expected, check_exact=True)
    assert actual["dominant"][:6].to_list() == [None, "total", "maximum", "maximum", "total", None]
    assert actual["breadth"][:6].to_list() == [0, 1, 0, 0, 1, 0]
    tied = actual.filter(pl.col("elementId").is_in(["b", "a"]))
    data = wide.select("elementId", pl.col("total").alias("frequency"), pl.lit("total").alias("grouping"))
    assert analysis.build_heatmap_data(data, tied, top_n=1)["elementId"].to_list() == ["a"]


@pytest.mark.parametrize(
    "width,subjects,missing,threshold",
    [
        (50, True, False, 0),
        (50, False, True, 0),
        (51, True, False, 0),
        (51, False, False, 1),
        (100, True, False, 0.125),
        (100, False, True, 0),
    ],
)
def test_wide_grouping(width, subjects, missing, threshold):
    categories = sorted(
        (
            ["total", "maximum", "__sum", "__max", "1", "10", "2", "中", "a,b", 'a"b']
            + [f"column{i}" for i in range(width)]
        )[:width]
    )
    values = np.random.default_rng(13).choice([0.0, 0.0, -2.0, -1.0, 1.0, 2.0, 3.0, 0.125, 1e-12], size=(120, width))
    values[:4] = np.array([0.0, -1.0, 1.0, np.nan])[:, None]
    values[4] = 0
    values[4, :2] = [1, -1]
    keys = {"elementId": [str(i) for i in range(120)]}
    if subjects:
        keys["subject"] = ["a", "b"] * 60
    wide = pl.DataFrame({**keys, **dict(zip(categories, values.T, strict=True))})
    if missing:
        wide = wide.drop(categories[-1])
    args = wide, categories, threshold, list(keys)
    expected = reference_metrics(*args)
    actual = analysis._grouping_metrics_from_wide(*args)
    assert_frame_equal(actual.drop("ri"), expected.drop("ri"), check_exact=True)
    # Parallel horizontal sums vary slightly even across runs of the original.
    assert_frame_equal(
        actual.select("ri"), expected.select("ri"), abs_tol=1e-14, rel_tol=0, check_exact=pl.thread_pool_size() == 1
    )
