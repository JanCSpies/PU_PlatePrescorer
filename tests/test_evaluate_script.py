"""Tests for scripts/evaluate.py, the stage E entry point (piece D1: the primary measure, the beat rule).

Written 2026-12-01, BEFORE the code (docs/design/modeling.md "Stage S at full scale" item 11 and
Verification item 7; ADR 051; rebuild.md "AIChemEco" item 7):

    evaluate.py NAME ROOT --validation BENCH

Every row is made up; no Chemlex, Pistachio or inventory row. The score tables are written directly
as parquet, in the eleven columns of stage S1 (S2c writes the same), and the library parquet is there
because ``platepu.score.sets.read_scored_sets`` reads it. The real class and benchmark configs are
copied into ``tmp_path/repo`` where every test runs (the ``in_repo`` fixture, the pattern of
tests/test_score_pu_scores_script.py); a small ``configs/evaluate.yml`` with 40 resamples is written
there, because the real one asks for 2,000.

The AIChemEco-like case (amide_coupling). Scored pairs: a1b1, a1b2, a2b1, a2b2 (acid, amine). Labels:
    c1  a1b1 T, a1b2 T, a2b1 F, a2b2 F
    c2  a1b1 T, a2b2 T, a2b1 F, a1b2 F
    c3  a1b1 T, a2b2 T                         (one outcome: left out of Q, and counted)
    c4  a3b1 T, flagged not scored             (never reaches the measure; c4 is not "skipped")
Pair scores: spy a1b1 4, a1b2 3, a2b2 2, a2b1 1 (c1 AUC 1, c2 AUC 3/4: mean 7/8 over 2 conditions);
G (size) constant (1/2); naive 5 minus the spy score (c1 0, c2 1/4: mean 1/8); B1 = spy, B7 constant.

The JACS.25-like case (buchwald_hartwig, one condition, pooled). Six scored pairs, positives h1n1, h1n2,
h2n2; spy perfect (1), G constant (1/2), naive reversed (0).

The label column must stay unread until every check has passed: ``ReadSpy`` records the columns of
every parquet read, and the failing runs must show none that asks for ``label``.

Added 2026-12-01 after three reviews (moment (a), piece D1), BEFORE the code. Stage E now
  1. reads the validation pairs without the library (``read_validation_pairs``): no library file needed;
  2. refuses a non-finite or non-numeric validation score, an S2c table whose ``config_sha256`` is not
     the hash of ``configs/models/<stem>.yml`` (``config_sha256`` of the loaded record), and an S1
     table whose models are not exactly the ``models`` of ``configs/models/baselines_<class>.yml`` or
     whose hash is not ``io.sha256`` of that file;
  3. refuses S2c reports that disagree on ``positives_sha256``, ``features_sha256`` or
     ``unlabeled_sha256``, and an S1 report that disagrees on the first two;
  4. checks the label-free structure (a repeated scored row) from a read without ``label``, then reads
     the seven columns and requires the same scored rows, and the same file hash before and after;
  5. refuses a scored ``label`` that is null or not bool;
  6. reports ``scores``, ``inputs``, ``overlap`` and ``conditions`` with ``in_q``.
The tmp repo therefore also holds ``configs/models/<stem>.yml`` (the three real S2c files) and a small
``configs/models/baselines_<class>.yml`` listing B1 and B7, the two baselines the fixture scores; the
fixture's S2c tables carry the real config hashes, and every run has its S2c and S1 report jsons.
The ``unlabeled_sha256`` of an S2c report is written as a list of two hashes.

Added 2026-12-01, BEFORE the code (piece D2; modeling.md item 11 and "Decided while building"):
  7. ``pair_level`` for a within_condition benchmark: the pooled ROC-AUC over the scored pairs, a pair
     positive when any of its scored conditions is positive (None or absent for a pooled benchmark);
  8. ``strata`` for a class listed under ``strata:`` in configs/evaluate.yml (amide_coupling:
     subclass): stage E reads F (key_stereo, subclass) before the label, maps each scored row's
     role-B substrate to its subclass and reports rows, pairs and every model's measure per subclass;
  9. ``mean_heavy_atoms`` and ``adversarial`` are copied from the S1 report unchanged.
Pair-level hand values, amide case. Pairs: a1b1 (T, T, T), a1b2 (T, F), a2b1 (F, F), a2b2 (F, T, T), so
a1b1, a1b2 and a2b2 are positive and a2b1 is not. Spy 4, 3, 2, 1: every positive above the negative, 1;
G constant, 1/2 (ties count one half); naive reversed, 0; B1 = spy, B7 = G. Strata, amide case: amine
b1 is an aniline, b2 an aliphatic_primary. Aniline rows: c1 a1b1 T, a2b1 F; c2 a1b1 T, a2b1 F; c3 a1b1 T,
5 rows over 2 pairs, Q = {c1, c2} (c3 holds one outcome): spy 1, G 1/2, naive 0, B1 1, B7 1/2.
Aliphatic_primary rows: c1 a1b2 T, a2b2 F; c2 a2b2 T, a1b2 F; c3 a2b2 T, 5 rows over 2 pairs, Q =
{c1, c2}: spy (c1 1, c2 0) 1/2, G 1/2, naive (c1 0, c2 1) 1/2, B1 1/2, B7 1/2.
"""

import importlib
import json
import shutil
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import sha256
from platepu.score.pu_config import config_sha256, load_pu_score_config

REPOSITORY = Path(__file__).parents[1]
STD = "std1"
SPY = "pu_score_spy_morgan_near"
SIZE = "pu_score_size"
NAIVE = "pu_score_naive_morgan_near"
LABEL_COLUMNS = {
    "key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "condition", "label", "scored",
}  # fmt: skip
SCORE_COLUMNS = [
    "score_set", "key_a_stereo", "key_b_stereo", "score", "model", "feature_block", "p_width",
    "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
EVALUATE_YML = """\
primary: {SPY}
control: {SIZE}
reported: [{NAIVE}]
resamples: 40
seed: 20261102
measure: {{aichemeco: within_condition, jacs25: pooled, chemlex: within_condition}}
strata: {{amide_coupling: subclass}}
"""
LEFT_OUT = 7
POSITIVES_HASH, FEATURES_HASH = "1" * 64, "2" * 64
UNLABELED_HASHES = ["3" * 64, "4" * 64]
OVERLAP = {
    "validation": {
        "in_p": {"stereo": 2, "flat": 3},
        "in_u": [{"draw": 0, "stereo": 1, "flat": 2}],
    },
    "library": {
        "in_p": {"stereo": 5, "flat": 6},
        "in_u": [{"draw": 0, "stereo": 7, "flat": 8}],
    },
}
SUBCLASS = {"b1": "aniline", "b2": "aliphatic_primary"}
MEAN_HEAVY_ATOMS = {"validation": 16.5, "library": 17.25}
BASELINES_YML = """\
model: baselines
seed: 1
models: [B1, B7]
unlabeled: unlabeled_literature_k10
adversarial: {block: morgan_near, seed: 1, repeats: 1, resamples: 1}
p_width: all
"""


@dataclass
class Case:
    """One class and its validation set: the roles, the library, the label rows and the scores."""

    name: str
    bench: str
    roles: tuple[str, str]
    library: list[tuple[str, str]]  # (key, role)
    labels: list[tuple[str, str, str, bool, bool]]  # (condition, a, b, label, scored)
    scores: dict[str, dict[tuple[str, str], float]]  # S2c stem -> pair -> score
    baselines: dict[str, dict[tuple[str, str], float]]  # S1 model -> pair -> score


def adversarial_for(case: Case) -> dict[str, dict[str, float]]:
    """What S1 reports per role; the numbers are made up and differ by role, so a swap shows."""
    return {
        role: {
            "auc": 0.9 - 0.1 * index, "adjusted_auc": 0.6 + 0.1 * index,
            "with_size_auc": 0.95 - 0.1 * index, "ci_low": 0.5 + index,
            "ci_high": 0.7 + index, "n_literature": 100 + index, "n_library": 10 + index,
        }
        for index, role in enumerate(case.roles)
    }  # fmt: skip


def amide() -> Case:
    pair_score = {
        ("a1", "b1"): 4.0,
        ("a1", "b2"): 3.0,
        ("a2", "b2"): 2.0,
        ("a2", "b1"): 1.0,
    }
    library = [
        ("a1", "acid"),
        ("a2", "acid"),
        ("a3", "acid"),
        ("b1", "amine"),
        ("b2", "amine"),
    ]
    labels = [
        ("c1", "a1", "b1", True, True), ("c1", "a1", "b2", True, True),
        ("c1", "a2", "b1", False, True), ("c1", "a2", "b2", False, True),
        ("c2", "a1", "b1", True, True), ("c2", "a2", "b2", True, True),
        ("c2", "a2", "b1", False, True), ("c2", "a1", "b2", False, True),
        ("c3", "a1", "b1", True, True), ("c3", "a2", "b2", True, True),
        ("c4", "a3", "b1", True, False),
    ]  # fmt: skip
    return Case(
        "amide_coupling", "aichemeco", ("acid", "amine"), library, labels,
        {
            SPY: pair_score,
            SIZE: {pair: 1.0 for pair in pair_score},
            NAIVE: {pair: 5.0 - score for pair, score in pair_score.items()},
        },
        {"B1": pair_score, "B7": {pair: 2.0 for pair in pair_score}},
    )  # fmt: skip


def jacs() -> Case:
    pair_score = {
        ("h1", "n1"): 6.0, ("h1", "n2"): 5.0, ("h2", "n2"): 4.0,
        ("h2", "n1"): 3.0, ("h3", "n2"): 2.0, ("h3", "n1"): 1.0,
    }  # fmt: skip
    positive = {("h1", "n1"), ("h1", "n2"), ("h2", "n2")}
    library = [(f"h{i}", "electrophile") for i in (1, 2, 3, 4)] + [
        ("n1", "amine"), ("n2", "amine")
    ]  # fmt: skip
    labels = [("one", a, b, (a, b) in positive, True) for a, b in pair_score]
    labels.append(("one", "h4", "n1", True, False))
    return Case(
        "buchwald_hartwig", "jacs25", ("electrophile", "amine"), library, labels,
        {
            SPY: pair_score,
            SIZE: {pair: 1.0 for pair in pair_score},
            NAIVE: {pair: 7.0 - score for pair, score in pair_score.items()},
        },
        {"B1": pair_score, "B7": {pair: 2.0 for pair in pair_score}},
    )  # fmt: skip


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Work in tmp_path/repo: the real benchmark and class configs, and a small evaluate.yml."""
    repo = tmp_path / "repo"
    (repo / "configs").mkdir(parents=True)
    shutil.copytree(
        REPOSITORY / "configs" / "benchmarks", repo / "configs" / "benchmarks"
    )
    shutil.copytree(REPOSITORY / "configs" / "classes", repo / "configs" / "classes")
    (repo / "configs" / "evaluate.yml").write_text(
        EVALUATE_YML.format(SPY=SPY, SIZE=SIZE, NAIVE=NAIVE), encoding="utf-8"
    )
    (repo / "configs" / "models").mkdir()
    for stem in (SPY, SIZE, NAIVE):
        shutil.copy(
            REPOSITORY / "configs" / "models" / f"{stem}.yml",
            repo / "configs" / "models" / f"{stem}.yml",
        )
    for class_name in ("amide_coupling", "buchwald_hartwig"):
        (repo / "configs" / "models" / f"baselines_{class_name}.yml").write_text(
            BASELINES_YML, encoding="utf-8"
        )
    monkeypatch.chdir(repo)


class ReadSpy:
    """Every parquet read, as (path, columns); ``columns`` is None when none were named."""

    def __init__(self) -> None:
        self.calls: list[tuple[str, list[str] | None]] = []

    def record(self, path: Any, columns: Any) -> None:
        self.calls.append((str(path), None if columns is None else list(columns)))

    def asks_for_label(self) -> list[tuple[str, list[str] | None]]:
        return [
            (path, columns)
            for path, columns in self.calls
            if (columns is None and path.endswith("labels.parquet"))
            or (columns is not None and "label" in columns)
        ]


@pytest.fixture
def spy(monkeypatch: pytest.MonkeyPatch) -> ReadSpy:
    spy = ReadSpy()
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def read_parquet(path: Any, *args: Any, columns: Any = None, **kwargs: Any) -> Any:
        spy.record(path, columns)
        return real_pandas(path, *args, columns=columns, **kwargs)

    def read_table(path: Any, *args: Any, columns: Any = None, **kwargs: Any) -> Any:
        spy.record(path, columns)
        return real_arrow(path, *args, columns=columns, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", read_parquet)
    monkeypatch.setattr(pq, "read_table", read_table)
    return spy


# --- fixtures on disk -------------------------------------------------------------------------


def s2c_hash(stem: str) -> str:
    """What an S2c table must carry: the hash of the loaded record, not of the file's bytes."""
    return config_sha256(load_pu_score_config(Path(f"configs/models/{stem}.yml")))


def s1_hash(case: Case) -> str:
    """What the S1 table must carry: ``io.sha256`` of the class's baselines config."""
    return sha256(Path(f"configs/models/baselines_{case.name}.yml"))


def score_frame(
    case: Case, pair_score: dict[tuple[str, str], float], model: str, config_hash: str
) -> pd.DataFrame:
    """Stage S1's eleven columns: the scored validation pairs, then the library cross product."""
    role_a, role_b = case.roles
    side_a = [key for key, role in case.library if role == role_a]
    side_b = [key for key, role in case.library if role == role_b]
    library = [(a, b) for a in side_a for b in side_b]
    rows = [("validation", a, b, score) for (a, b), score in pair_score.items()]
    rows += [("library", a, b, float(i)) for i, (a, b) in enumerate(library)]
    return pd.DataFrame(rows, columns=["score_set", "key_a_stereo", "key_b_stereo", "score"]).assign(
        score=lambda frame: frame["score"].astype("float32"),
        model=model, feature_block="morgan_near", p_width="all", seed=7,
        config_sha256=config_hash, std_version=STD, licence="internal",
    )  # fmt: skip


def write_case(root: Path, case: Case, left_out: int = LEFT_OUT) -> None:
    """Library, labels (+ the benchmark's labels.report.json), the S2c tables and the S1 table.

    The amide case writes F first and names its real sha256 as ``features_sha256`` in every report
    (stage E binds its strata read to that generation); BH has no F file and keeps a placeholder.
    """
    features_hash = FEATURES_HASH
    if case.name == "amide_coupling":
        write_features(root, case)
        features_hash = sha256(features_file(root, case))
    library = pd.DataFrame(
        {
            "role": [role for _, role in case.library],
            "key_stereo": [key for key, _ in case.library],
            "key_flat": [key for key, _ in case.library],
            "smiles": "C",
            "std_version": STD,
        }
    )
    library_path = root / "private" / "library" / f"{case.name}.parquet"
    library_path.parent.mkdir(parents=True, exist_ok=True)
    library.to_parquet(library_path)
    labels = pd.DataFrame(
        case.labels, columns=["condition", "a", "b", "label", "scored"]
    )
    labels = labels.assign(
        key_a_stereo=labels["a"], key_b_stereo=labels["b"],
        key_a_flat=labels["a"], key_b_flat=labels["b"],
        std_version=STD, licence="open", conversion_mean=12.5,
    ).drop(columns=["a", "b"])  # fmt: skip
    folder = root / "private" / "benchmarks" / case.bench
    folder.mkdir(parents=True, exist_ok=True)
    labels.to_parquet(folder / "labels.parquet")
    (folder / "labels.report.json").write_text(
        json.dumps(
            {
                "rows_left_out_for_test_substrate": left_out,
                "table_sha256": sha256(folder / "labels.parquet"),
            }
        ),
        encoding="utf-8",
    )
    scores = root / "private" / "scores" / case.name
    scores.mkdir(parents=True, exist_ok=True)
    for stem, pair_score in case.scores.items():
        score_frame(case, pair_score, "pair_hgb", s2c_hash(stem)).to_parquet(
            scores / f"{stem}.parquet"
        )
        (scores / f"{stem}.report.json").write_text(
            json.dumps(
                {
                    "stage": "score_pu_scores",
                    "positives_sha256": POSITIVES_HASH,
                    "features_sha256": features_hash,
                    "unlabeled_sha256": UNLABELED_HASHES,
                    "table_sha256": sha256(scores / f"{stem}.parquet"),
                }
            ),
            encoding="utf-8",
        )
    baselines = [
        score_frame(case, scored, model, s1_hash(case))
        for model, scored in case.baselines.items()
    ]
    pd.concat(baselines, ignore_index=True).to_parquet(scores / "baselines.parquet")
    (scores / "baselines.report.json").write_text(
        json.dumps(
            {
                "stage": "score_baselines",
                "positives_sha256": POSITIVES_HASH,
                "features_sha256": features_hash,
                "unlabeled_sha256": UNLABELED_HASHES,
                "table_sha256": sha256(scores / "baselines.parquet"),
                "labels": {
                    "path": f"private/benchmarks/{case.bench}/labels.parquet",
                    "sha256": sha256(folder / "labels.parquet"),
                },
                "overlap": OVERLAP,
                "mean_heavy_atoms": MEAN_HEAVY_ATOMS,
                "adversarial": adversarial_for(case),
            }
        ),
        encoding="utf-8",
    )


def features_file(root: Path, case: Case) -> Path:
    return root / "private" / "features" / case.name / "substrates.parquet"


def write_features(root: Path, case: Case) -> None:
    """Stage F's table, with the columns beside key_stereo and subclass that E must not need."""
    keys = [key for key, _ in case.library]
    path = features_file(root, case)
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "key_stereo": keys,
            "key_flat": keys,
            "subclass": [SUBCLASS.get(key) for key in keys],
            "n_heavy_atoms": 9,
            "std_version": STD,
        }
    ).to_parquet(path)


def labels_file(root: Path, case: Case) -> Path:
    return root / "private" / "benchmarks" / case.bench / "labels.parquet"


def report_path(root: Path, case: Case) -> Path:
    return root / "private" / "evaluation" / case.name / f"{case.bench}.report.json"


def run(root: Path, case: Case) -> dict[str, Any]:
    """Run the script (imported here, so each test fails by itself until it exists)."""
    module = importlib.import_module("evaluate")
    module.main([case.name, str(root), "--validation", case.bench])
    return json.loads(report_path(root, case).read_text(encoding="utf-8"))


def rebind(path: Path) -> None:
    """Make the report beside a score table name the table's bytes as they are now."""
    report = path.with_suffix(".report.json")
    data = json.loads(report.read_text(encoding="utf-8"))
    report.write_text(
        json.dumps(data | {"table_sha256": sha256(path)}), encoding="utf-8"
    )


def rebind_labels(path: Path) -> None:
    """Make the labels report and every S1 report name the labels file's bytes as they are now."""
    here = sha256(path)
    report = path.with_suffix(".report.json")
    data = json.loads(report.read_text(encoding="utf-8"))
    report.write_text(json.dumps(data | {"table_sha256": here}), encoding="utf-8")
    root = path.parents[3]
    for s1 in (root / "private" / "scores").glob("*/baselines.report.json"):
        data = json.loads(s1.read_text(encoding="utf-8"))
        data["labels"]["sha256"] = here
        s1.write_text(json.dumps(data), encoding="utf-8")


def rewrite(path: Path, change: Callable[[pd.DataFrame], pd.DataFrame]) -> None:
    """Rewrite a table; a score table stays bound to its report, so only the change is tested."""
    pd.read_parquet(path).pipe(change).to_parquet(path)
    if path.with_suffix(".report.json").exists() and "/scores/" in str(path):
        rebind(path)
    if path.name == "labels.parquet":
        rebind_labels(path)


def scores_file(root: Path, case: Case, stem: str) -> Path:
    return root / "private" / "scores" / case.name / f"{stem}.parquet"


@pytest.fixture
def amide_root(tmp_path: Path) -> tuple[Path, Case]:
    root, case = tmp_path / "derived", amide()
    write_case(root, case)
    return root, case


# --- the AIChemEco-like case ------------------------------------------------------------------


def test_aichemeco_primary_measure_by_hand(amide_root: tuple[Path, Case]) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["measure"] == "within_condition"
    assert report["models"][SPY] == {"value": pytest.approx(0.875), "n_conditions": 2}
    assert report["models"][SIZE] == {"value": pytest.approx(0.5), "n_conditions": 2}
    assert report["models"][NAIVE] == {"value": pytest.approx(0.125), "n_conditions": 2}


def test_aichemeco_baselines_are_keyed_by_their_s1_model_name(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["models"]["B1"] == {"value": pytest.approx(0.875), "n_conditions": 2}
    assert report["models"]["B7"] == {"value": pytest.approx(0.5), "n_conditions": 2}
    assert set(report["models"]) == {SPY, SIZE, NAIVE, "B1", "B7"}


def test_aichemeco_condition_with_one_outcome_is_left_out_of_q_and_counted(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["conditions"] == {
        "used": 2,
        "in_q": ["c1", "c2"],
        "skipped": ["c3"],
    }


def test_aichemeco_counts_scored_rows_and_pairs_only(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["rows"] == 10  # the eleventh row is flagged not scored
    assert report["pairs"] == 4


def test_aichemeco_beat_is_the_spy_against_the_size_control(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    beat = run(root, case)["beat"]
    assert beat["model"] == SPY
    assert beat["control"] == SIZE
    assert beat["observed"] == pytest.approx(0.875 - 0.5)
    assert beat["kept"] + beat["discarded"] == 40
    assert beat["low"] <= beat["high"]
    assert beat["beats"] is (beat["low"] > 0)


def test_aichemeco_reported_arm_has_an_interval_and_no_verdict(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    reported = run(root, case)["reported"]
    assert set(reported) == {NAIVE}
    assert "beats" not in reported[NAIVE]
    assert reported[NAIVE]["observed"] == pytest.approx(0.125 - 0.5)
    assert reported[NAIVE]["kept"] + reported[NAIVE]["discarded"] == 40


def test_aichemeco_rows_left_out_are_copied_from_the_labels_report(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    assert run(root, case)["rows_left_out_for_test_substrate"] == LEFT_OUT


def test_report_names_the_labels_and_the_configs_by_hash(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["labels"] == {
        "path": "private/benchmarks/aichemeco/labels.parquet",
        "sha256": sha256(labels_file(root, case)),
    }
    expected = [
        "configs/evaluate.yml",
        "configs/classes/amide_coupling.yml",
        "configs/benchmarks/aichemeco.yml",
    ]
    assert report["configs"] == {name: sha256(Path(name)) for name in expected}


def test_two_runs_differ_only_in_written_at(amide_root: tuple[Path, Case]) -> None:
    root, case = amide_root
    first, second = run(root, case), run(root, case)
    first.pop("written_at"), second.pop("written_at")
    assert first == second


def test_report_is_written_where_stage_e_writes_it(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    run(root, case)
    assert report_path(root, case) == (
        root / "private" / "evaluation" / "amide_coupling" / "aichemeco.report.json"
    )
    assert report_path(root, case).is_file()


# --- what is read, and when -------------------------------------------------------------------


def test_labels_are_read_once_with_exactly_the_seven_columns_after_the_scores(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    run(root, case)
    asked = spy.asks_for_label()
    assert asked, "the spy saw no label read: it is not watching"
    assert all(set(columns or []) == LABEL_COLUMNS for _, columns in asked)
    last_score_read = max(
        index for index, (path, _) in enumerate(spy.calls) if "/scores/" in path
    )
    first_label_read = spy.calls.index(asked[0])
    assert first_label_read > last_score_read


def test_the_label_free_structure_of_the_labels_is_read_before_the_label(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """Every earlier read of the labels names columns, and none of them is ``label``.

    Since the Codex re-check of 2026-12-01 the structure is parsed from the same byte snapshot as
    the labels (so both reads see one generation by construction); a snapshot read has no path."""
    root, case = amide_root
    run(root, case)
    by_path = [
        (index, columns)
        for index, (path, columns) in enumerate(spy.calls)
        if path.endswith("labels.parquet") or "BytesIO" in path
    ]
    by_path = [
        (index, columns) for index, columns in by_path if "label" not in (columns or [])
    ]
    assert by_path, "no label-free read of the labels came first"
    assert all(columns is not None and "label" not in columns for _, columns in by_path)
    structure = {"key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"}
    assert any(structure | {"condition", "scored"} <= set(c or []) for _, c in by_path)
    asked = spy.asks_for_label()
    assert len(asked) == 1  # the one outcome read, from the snapshot bytes
    assert set(asked[0][1] or []) == LABEL_COLUMNS
    assert spy.calls.index(asked[0]) > max(index for index, _ in by_path)


def fail_with(root: Path, case: Case, spy: ReadSpy, match: str) -> None:
    """The run raises ValueError naming ``match``, and no read asked for ``label``."""
    with pytest.raises(ValueError, match=match):
        run(root, case)
    assert spy.asks_for_label() == []


def test_validation_set_that_is_a_test_set_raises_before_any_read(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    case.bench = "chemlex"  # configs/benchmarks/chemlex.yml says split: test
    with pytest.raises(ValueError, match="validation"):
        run(root, case)
    assert spy.calls == []


def test_benchmark_without_a_measure_entry_raises(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    Path("configs/evaluate.yml").write_text(
        EVALUATE_YML.replace(
            "{aichemeco: within_condition, jacs25: pooled, chemlex: within_condition}",
            "{jacs25: pooled}",
        ).format(SPY=SPY, SIZE=SIZE, NAIVE=NAIVE),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="aichemeco"):
        run(root, case)


def test_model_missing_a_validation_pair_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(
        scores_file(root, case, SPY),
        lambda t: t.drop(t.index[(t["score_set"] == "validation")][0]),
    )
    fail_with(root, case, spy, SPY)


def test_control_with_an_extra_validation_pair_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root

    def add_pair(table: pd.DataFrame) -> pd.DataFrame:
        extra = (
            table[table["score_set"] == "library"]
            .iloc[[0]]
            .assign(score_set="validation")
        )
        return pd.concat([table, extra], ignore_index=True)

    rewrite(scores_file(root, case, SIZE), add_pair)
    fail_with(root, case, spy, SIZE)


def test_reported_model_with_a_duplicate_validation_pair_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(
        scores_file(root, case, NAIVE),
        lambda t: pd.concat(
            [t, t[t["score_set"] == "validation"].iloc[[0]]], ignore_index=True
        ),
    )
    fail_with(root, case, spy, NAIVE)


def test_model_with_two_config_hashes_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(
        scores_file(root, case, SPY),
        lambda t: t.assign(config_sha256=[s2c_hash(SPY)] * (len(t) - 1) + ["d" * 64]),
    )
    fail_with(root, case, spy, SPY)


def test_baseline_missing_a_validation_pair_raises_naming_its_model(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root

    def drop_one_b7_pair(table: pd.DataFrame) -> pd.DataFrame:
        first = table.index[
            (table["model"] == "B7") & (table["score_set"] == "validation")
        ][0]
        return table.drop(first)

    rewrite(scores_file(root, case, "baselines"), drop_one_b7_pair)
    fail_with(root, case, spy, "B7")


def test_baseline_with_two_config_hashes_raises_naming_its_model(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root

    def split_hash(table: pd.DataFrame) -> pd.DataFrame:
        table = table.copy()
        table.loc[table.index[table["model"] == "B1"][0], "config_sha256"] = "d" * 64
        return table

    rewrite(scores_file(root, case, "baselines"), split_hash)
    fail_with(root, case, spy, "B1")


def test_missing_score_table_raises_before_the_label_is_read(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    scores_file(root, case, NAIVE).unlink()
    fail_with(root, case, spy, NAIVE)


# --- the JACS.25-like case (pooled) -----------------------------------------------------------


@pytest.fixture
def jacs_root(tmp_path: Path) -> tuple[Path, Case]:
    root, case = tmp_path / "derived", jacs()
    write_case(root, case, left_out=436)
    return root, case


def test_jacs25_primary_measure_is_the_pooled_auc(jacs_root: tuple[Path, Case]) -> None:
    root, case = jacs_root
    report = run(root, case)
    assert report["measure"] == "pooled"
    assert report["models"][SPY] == {"value": pytest.approx(1.0), "n_conditions": 1}
    assert report["models"][SIZE] == {"value": pytest.approx(0.5), "n_conditions": 1}
    assert report["models"][NAIVE] == {"value": pytest.approx(0.0), "n_conditions": 1}
    assert report["models"]["B1"]["value"] == pytest.approx(1.0)
    assert report["models"]["B7"]["value"] == pytest.approx(0.5)


def test_jacs25_counts_and_beat(jacs_root: tuple[Path, Case]) -> None:
    root, case = jacs_root
    report = run(root, case)
    assert report.get("conditions") is None
    assert (report["rows"], report["pairs"]) == (6, 6)
    assert report["rows_left_out_for_test_substrate"] == 436
    assert report["beat"]["observed"] == pytest.approx(0.5)
    assert report["beat"]["beats"] is (report["beat"]["low"] > 0)
    assert report["reported"][NAIVE]["observed"] == pytest.approx(-0.5)


def test_jacs25_pair_with_two_scored_rows_raises_before_the_label_is_read(
    jacs_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = jacs_root
    rewrite(
        labels_file(root, case),
        lambda t: pd.concat([t, t[t["scored"]].iloc[[0]]], ignore_index=True),
    )
    spy.calls.clear()  # the fixture's own rewrite read the file; only the run counts
    fail_with(root, case, spy, "pair")


def test_jacs25_pair_scored_in_two_conditions_raises_before_the_label_is_read(
    jacs_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """Pooled: a pair twice is a repeated pair even when the condition names differ."""
    root, case = jacs_root
    rewrite(
        labels_file(root, case),
        lambda t: pd.concat(
            [t, t[t["scored"]].iloc[[0]].assign(condition="two")], ignore_index=True
        ),
    )
    spy.calls.clear()  # the fixture's own rewrite read the file; only the run counts
    fail_with(root, case, spy, "pair")


# --- stage E reads the validation pairs and never the library ---------------------------------


def test_stage_e_runs_with_no_library_file(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    (root / "private" / "library" / f"{case.name}.parquet").unlink()
    report = run(root, case)
    assert report["pairs"] == 4
    assert not [path for path, _ in spy.calls if "/library/" in path]


# --- scores that are refused before the label is read -----------------------------------------


def spoil_score(table: pd.DataFrame, model: str | None, bad: object) -> pd.DataFrame:
    """One validation score (of ``model`` in a baselines table) made ``bad``; a string spoils the column."""
    first = table.index[
        (table["score_set"] == "validation")
        & (table["model"] == (model or table["model"].iloc[0]))
    ][0]
    if isinstance(bad, str):
        scores = table["score"].astype(str)
        scores[first] = bad
        return table.assign(score=scores)
    scores = table["score"].astype("float64")
    scores[first] = bad
    return table.assign(score=scores)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf"), "high"])
def test_s2c_validation_score_that_is_not_a_finite_number_raises_naming_the_model(
    amide_root: tuple[Path, Case], spy: ReadSpy, bad: object
) -> None:
    root, case = amide_root
    rewrite(scores_file(root, case, SPY), lambda t: spoil_score(t, None, bad))
    fail_with(root, case, spy, SPY)


def test_s2c_validation_score_that_is_null_raises_naming_the_model(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """A null is not a NaN in the file; pandas gives both back as NaN, so write it by arrow."""
    root, case = amide_root
    path = scores_file(root, case, SIZE)
    table = pq.read_table(path)
    scores = table["score"].to_pylist()
    scores[0] = None  # the first row is a validation row
    spoiled = table.set_column(
        table.schema.get_field_index("score"), "score", pa.array(scores, pa.float32())
    )
    pq.write_table(spoiled, path)
    rebind(path)
    fail_with(root, case, spy, SIZE)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), "high"])
def test_baseline_validation_score_that_is_not_a_finite_number_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy, bad: object
) -> None:
    root, case = amide_root
    rewrite(scores_file(root, case, "baselines"), lambda t: spoil_score(t, "B7", bad))
    fail_with(root, case, spy, "B7")


def test_g_table_copied_over_the_spy_path_raises_naming_the_spy(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """Same pairs, same shape, one config hash: only the hash of the spy's yml tells them apart."""
    root, case = amide_root
    shutil.copy(scores_file(root, case, SIZE), scores_file(root, case, SPY))
    rebind(scores_file(root, case, SPY))
    fail_with(root, case, spy, SPY)


def test_s2c_table_with_the_hash_of_the_file_bytes_not_of_the_record_raises(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    file_hash = sha256(Path(f"configs/models/{NAIVE}.yml"))
    assert file_hash != s2c_hash(NAIVE)
    rewrite(scores_file(root, case, NAIVE), lambda t: t.assign(config_sha256=file_hash))
    fail_with(root, case, spy, NAIVE)


def test_s2c_table_with_one_null_config_hash_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root

    def null_one_hash(table: pd.DataFrame) -> pd.DataFrame:
        hashes = [s2c_hash(SPY)] * len(table)
        hashes[0] = None  # type: ignore[call-overload]
        return table.assign(config_sha256=hashes)

    rewrite(scores_file(root, case, SPY), null_one_hash)
    fail_with(root, case, spy, SPY)


def test_s1_table_with_a_hash_that_is_not_the_baselines_file_raises(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(
        scores_file(root, case, "baselines"), lambda t: t.assign(config_sha256="e" * 64)
    )
    fail_with(root, case, spy, "baselines|B1|B7")


def test_s1_table_is_stale_when_the_baselines_file_changed_after_the_run(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    path = Path(f"configs/models/baselines_{case.name}.yml")
    path.write_text(path.read_text(encoding="utf-8") + "# edited\n", encoding="utf-8")
    fail_with(root, case, spy, "baselines|B1|B7")


def test_s1_table_missing_a_listed_baseline_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(scores_file(root, case, "baselines"), lambda t: t[t["model"] != "B7"])
    fail_with(root, case, spy, "B7")


def test_s1_table_with_a_baseline_the_file_does_not_list_raises_naming_it(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(
        scores_file(root, case, "baselines"),
        lambda t: pd.concat(
            [t, t[t["model"] == "B7"].assign(model="B0")], ignore_index=True
        ),
    )
    fail_with(root, case, spy, "B0")


def test_empty_s1_table_raises(amide_root: tuple[Path, Case], spy: ReadSpy) -> None:
    root, case = amide_root
    rewrite(scores_file(root, case, "baselines"), lambda t: t.iloc[0:0])
    fail_with(root, case, spy, "baselines|B1|B7")


# --- one input generation ---------------------------------------------------------------------


def edit_report(path: Path, **changes: object) -> None:
    path.write_text(
        json.dumps(json.loads(path.read_text(encoding="utf-8")) | changes),
        encoding="utf-8",
    )


@pytest.mark.parametrize("stem", [SIZE, NAIVE])
@pytest.mark.parametrize(
    "key", ["positives_sha256", "features_sha256", "unlabeled_sha256"]
)
def test_s2c_reports_from_different_inputs_raise_naming_the_stem_and_the_hash(
    amide_root: tuple[Path, Case], spy: ReadSpy, stem: str, key: str
) -> None:
    root, case = amide_root
    other: object = ["9" * 64] if key == "unlabeled_sha256" else "9" * 64
    edit_report(
        scores_file(root, case, stem).with_suffix(".report.json"), **{key: other}
    )
    fail_with(root, case, spy, f"(?s)(?=.*{stem})(?=.*{'9' * 64})")


@pytest.mark.parametrize("key", ["positives_sha256", "features_sha256"])
def test_s1_report_from_different_inputs_raises_naming_baselines_and_the_hash(
    amide_root: tuple[Path, Case], spy: ReadSpy, key: str
) -> None:
    root, case = amide_root
    edit_report(
        scores_file(root, case, "baselines").with_suffix(".report.json"),
        **{key: "9" * 64},
    )
    fail_with(root, case, spy, f"(?s)(?=.*baselines)(?=.*{'9' * 64})")


def test_missing_s2c_report_raises_naming_the_stem(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    scores_file(root, case, NAIVE).with_suffix(".report.json").unlink()
    fail_with(root, case, spy, NAIVE)


def test_missing_s1_report_raises_naming_baselines(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    scores_file(root, case, "baselines").with_suffix(".report.json").unlink()
    fail_with(root, case, spy, "baselines")


# --- label-free row checks --------------------------------------------------------------------


def test_aichemeco_scored_row_repeated_in_one_condition_raises_before_the_label_is_read(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """(a1, b1) is in c1, c2 and c3, which is fine; twice in c1 is not."""
    root, case = amide_root
    rewrite(
        labels_file(root, case),
        lambda t: pd.concat([t, t[t["scored"]].iloc[[0]]], ignore_index=True),
    )
    spy.calls.clear()  # the fixture's own rewrite read the file; only the run counts
    fail_with(root, case, spy, "c1")


def tamper_at_label_read(
    monkeypatch: pytest.MonkeyPatch,
    path: Path,
    change: Callable[[pd.DataFrame], pd.DataFrame],
    restore: bool,
) -> None:
    """Change the labels file just before the read that asks for ``label``; put it back after."""
    real = pd.read_parquet
    done: list[bool] = []

    def read_parquet(file: Any, *args: Any, columns: Any = None, **kwargs: Any) -> Any:
        if done or columns is None or "label" not in columns:
            return real(file, *args, columns=columns, **kwargs)
        done.append(True)
        original = path.read_bytes()
        change(real(path)).to_parquet(path)
        table = real(file, *args, columns=columns, **kwargs)
        if restore:
            path.write_bytes(original)
        return table

    real_arrow = pq.read_table

    def read_table(file: Any, *args: Any, columns: Any = None, **kwargs: Any) -> Any:
        # The label read may go through pyarrow (from the snapshot bytes); tamper there too.
        if done or columns is None or "label" not in columns:
            return real_arrow(file, *args, columns=columns, **kwargs)
        done.append(True)
        original = path.read_bytes()
        change(real(path)).to_parquet(path)
        table = real_arrow(file, *args, columns=columns, **kwargs)
        if restore:
            path.write_bytes(original)
        return table

    monkeypatch.setattr(pd, "read_parquet", read_parquet)
    monkeypatch.setattr(pq, "read_table", read_table)


@pytest.mark.parametrize(
    "change",
    [
        lambda t: t.assign(condition=t["condition"].replace("c2", "c9")),
        lambda t: t.drop(t.index[t["scored"]][0]),
    ],
    ids=["a condition renamed", "a scored row missing"],
)
def test_label_read_tampered_and_restored_cannot_reach_the_outcomes_from_the_snapshot(
    amide_root: tuple[Path, Case],
    monkeypatch: pytest.MonkeyPatch,
    change: Callable[[pd.DataFrame], pd.DataFrame],
) -> None:
    """The outcomes come from the bytes read at the start, so a file changed and put back at the
    label read changes nothing: the run succeeds and reports what an untouched run reports."""
    root, case = amide_root
    untouched = run(root, case)
    tamper_at_label_read(monkeypatch, labels_file(root, case), change, restore=True)
    tampered = run(root, case)
    untouched.pop("written_at"), tampered.pop("written_at")
    assert tampered == untouched


def test_labels_file_that_changed_while_the_run_read_it_raises(
    amide_root: tuple[Path, Case], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Same rows in the end; only a column nobody reads moved, so only the hash can notice."""
    root, case = amide_root
    tamper_at_label_read(
        monkeypatch,
        labels_file(root, case),
        lambda t: t.assign(conversion_mean=99.0),
        restore=False,
    )
    with pytest.raises(ValueError, match="changed while the run read it"):
        run(root, case)
    assert not report_path(root, case).exists()


# --- malformed outcomes -----------------------------------------------------------------------


@pytest.mark.parametrize(
    "spoil",
    [
        lambda t: t.assign(label=t["label"].astype(float).where(t.index != 0)),
        lambda t: t.assign(label=t["label"].astype(int)),
        lambda t: t.assign(
            label=pd.Series(t["label"], dtype="boolean").where(t.index != 0)
        ),
    ],
    ids=["float with NaN", "int 0/1", "null"],
)
def test_scored_row_whose_label_is_null_or_not_bool_raises_naming_label(
    amide_root: tuple[Path, Case], spoil: Callable[[pd.DataFrame], pd.DataFrame]
) -> None:
    root, case = amide_root
    rewrite(labels_file(root, case), spoil)
    with pytest.raises(ValueError, match=r"\blabel\b"):
        run(root, case)


def test_unscored_row_with_a_null_label_is_not_a_malformed_outcome(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    rewrite(
        labels_file(root, case),
        lambda t: t.assign(
            label=pd.Series(t["label"], dtype="boolean").where(t["scored"])
        ),
    )
    assert run(root, case)["rows"] == 10


# --- what the report adds ---------------------------------------------------------------------


def test_report_names_every_score_table_by_its_config_hash_and_file_hash(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    scores = run(root, case)["scores"]
    assert set(scores) == {SPY, SIZE, NAIVE, "baselines"}
    for stem in (SPY, SIZE, NAIVE):
        assert scores[stem] == {
            "config_sha256": s2c_hash(stem),
            "sha256": sha256(scores_file(root, case, stem)),
        }
    assert scores["baselines"] == {
        "config_sha256": s1_hash(case),
        "sha256": sha256(scores_file(root, case, "baselines")),
    }


def test_report_carries_the_common_input_hashes_of_the_s2c_reports(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    assert run(root, case)["inputs"] == {
        "positives_sha256": POSITIVES_HASH,
        "features_sha256": sha256(features_file(root, case)),
        "unlabeled_sha256": UNLABELED_HASHES,
    }


def test_report_copies_the_validation_overlap_of_the_s1_report(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    assert run(root, case)["overlap"] == OVERLAP["validation"]


# --- each score table is bound to its report --------------------------------------------------

BOUND = [SPY, SIZE, NAIVE, "baselines"]


def reverse_rows(path: Path) -> None:
    """Same rows, other bytes: the table as a later run might have rewritten it."""
    pd.read_parquet(path).iloc[::-1].reset_index(drop=True).to_parquet(path)
    assert (
        sha256(path)
        != json.loads(path.with_suffix(".report.json").read_text(encoding="utf-8"))[
            "table_sha256"
        ]
    )


@pytest.mark.parametrize("stem", BOUND)
def test_score_table_rewritten_after_its_report_raises_naming_it_and_table_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy, stem: str
) -> None:
    root, case = amide_root
    reverse_rows(scores_file(root, case, stem))
    fail_with(root, case, spy, f"(?s)(?=.*{stem})(?=.*table_sha256)")


@pytest.mark.parametrize("stem", BOUND)
def test_report_without_table_sha256_raises_naming_the_table_and_table_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy, stem: str
) -> None:
    root, case = amide_root
    report = scores_file(root, case, stem).with_suffix(".report.json")
    data = json.loads(report.read_text(encoding="utf-8"))
    del data["table_sha256"]
    report.write_text(json.dumps(data), encoding="utf-8")
    fail_with(root, case, spy, f"(?s)(?=.*{stem})(?=.*table_sha256)")


@pytest.mark.parametrize("stem", BOUND)
def test_score_table_replaced_while_the_run_read_it_raises_naming_it(
    amide_root: tuple[Path, Case],
    spy: ReadSpy,
    monkeypatch: pytest.MonkeyPatch,
    stem: str,
) -> None:
    """The hash before the read matches the report; the hash after does not."""
    root, case = amide_root
    target = scores_file(root, case, stem)
    real = pd.read_parquet
    done: list[bool] = []

    def read_then_replace(
        file: Any, *args: Any, columns: Any = None, **kwargs: Any
    ) -> Any:
        table = real(file, *args, columns=columns, **kwargs)
        if str(file) == str(target) and not done:
            done.append(True)
            table.iloc[::-1].reset_index(drop=True).to_parquet(target)
        return table

    monkeypatch.setattr(pd, "read_parquet", read_then_replace)
    fail_with(root, case, spy, f"(?s)(?=.*{stem})(?=.*table_sha256)")


# --- S1 and S2c score one U generation --------------------------------------------------------


def test_s1_report_from_another_u_generation_raises_naming_baselines_and_the_hash(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    edit_report(
        scores_file(root, case, "baselines").with_suffix(".report.json"),
        unlabeled_sha256=["9" * 64, UNLABELED_HASHES[1]],
    )
    fail_with(root, case, spy, f"(?s)(?=.*baselines)(?=.*{'9' * 64})")


def test_s1_report_with_the_u_draws_in_another_order_raises_naming_baselines(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    edit_report(
        scores_file(root, case, "baselines").with_suffix(".report.json"),
        unlabeled_sha256=UNLABELED_HASHES[::-1],
    )
    fail_with(root, case, spy, "baselines")


# --- the labels are read from one snapshot ----------------------------------------------------


def test_report_labels_hash_is_the_hash_of_the_bytes_the_outcomes_came_from(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    assert run(root, case)["labels"]["sha256"] == sha256(labels_file(root, case))


# --- pair level: the any-condition label (piece D2) -------------------------------------------


def test_aichemeco_pair_level_auc_by_hand(amide_root: tuple[Path, Case]) -> None:
    """a1b1, a1b2, a2b2 are positive on some condition, a2b1 on none; ties count one half."""
    root, case = amide_root
    pair_level = run(root, case)["pair_level"]
    assert pair_level[SPY] == pytest.approx(1.0)
    assert pair_level[SIZE] == pytest.approx(0.5)
    assert pair_level[NAIVE] == pytest.approx(0.0)
    assert pair_level["B1"] == pytest.approx(1.0)
    assert pair_level["B7"] == pytest.approx(0.5)
    assert set(pair_level) == {SPY, SIZE, NAIVE, "B1", "B7"}


def test_pair_level_calls_a_pair_positive_when_any_condition_is_not_when_all(
    amide_root: tuple[Path, Case],
) -> None:
    """Spy a1b1 1, a1b2 4, a2b2 3, a2b1 2. Any positive: a1b1, a1b2, a2b2 against a2b1 (2): 4 and 3
    win, 1 loses, 2/3. Positive on all conditions would leave a1b1 alone, against 4, 3, 2: 0."""
    root, case = amide_root
    case.scores[SPY] = {
        ("a1", "b1"): 1.0,
        ("a1", "b2"): 4.0,
        ("a2", "b2"): 3.0,
        ("a2", "b1"): 2.0,
    }
    write_case(root, case)
    assert run(root, case)["pair_level"][SPY] == pytest.approx(2 / 3)


def test_jacs25_pooled_benchmark_has_no_pair_level(
    jacs_root: tuple[Path, Case],
) -> None:
    root, case = jacs_root
    assert run(root, case).get("pair_level") is None


# --- strata: the amine subclass (piece D2) ----------------------------------------------------


def test_amide_strata_are_the_amine_subclasses_with_their_sizes(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    strata = run(root, case)["strata"]
    assert set(strata) == {"aniline", "aliphatic_primary"}
    assert (strata["aniline"]["rows"], strata["aniline"]["pairs"]) == (5, 2)
    assert (
        strata["aliphatic_primary"]["rows"],
        strata["aliphatic_primary"]["pairs"],
    ) == (5, 2)


def test_aniline_stratum_measure_by_hand(amide_root: tuple[Path, Case]) -> None:
    root, case = amide_root
    models = run(root, case)["strata"]["aniline"]["models"]
    assert models[SPY] == {"value": pytest.approx(1.0), "n_conditions": 2}
    assert models[SIZE] == {"value": pytest.approx(0.5), "n_conditions": 2}
    assert models[NAIVE] == {"value": pytest.approx(0.0), "n_conditions": 2}
    assert models["B1"] == {"value": pytest.approx(1.0), "n_conditions": 2}
    assert models["B7"] == {"value": pytest.approx(0.5), "n_conditions": 2}


def test_aliphatic_primary_stratum_measure_by_hand(
    amide_root: tuple[Path, Case],
) -> None:
    """c1 and c2 point the other way on this stratum, so the spy is 1 and 0, mean 1/2."""
    root, case = amide_root
    models = run(root, case)["strata"]["aliphatic_primary"]["models"]
    assert set(models) == {SPY, SIZE, NAIVE, "B1", "B7"}
    for model in models:
        assert models[model] == {"value": pytest.approx(0.5), "n_conditions": 2}


def test_strata_rows_add_up_to_the_scored_rows(amide_root: tuple[Path, Case]) -> None:
    root, case = amide_root
    report = run(root, case)
    assert (
        sum(stratum["rows"] for stratum in report["strata"].values()) == report["rows"]
    )


def test_a_class_not_listed_under_strata_has_none(jacs_root: tuple[Path, Case]) -> None:
    root, case = jacs_root
    assert not run(root, case).get("strata")


def test_f_is_read_for_key_stereo_and_subclass_before_the_label(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    run(root, case)
    reads = [
        (index, columns)
        for index, (path, columns) in enumerate(spy.calls)
        if "/features/" in path
    ]
    assert len(reads) == 1
    assert set(reads[0][1] or []) == {"key_stereo", "subclass"}
    assert reads[0][0] < spy.calls.index(spy.asks_for_label()[0])


def test_a_scored_amine_missing_from_f_raises_before_the_label_is_read(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    rewrite(features_file(root, case), lambda t: t[t["key_stereo"] != "b2"])
    rebind_features(
        root, case
    )  # F is the generation the reports name; only b2 is missing
    spy.calls.clear()
    fail_with(root, case, spy, "b2")


def rebind_features(root: Path, case: Case) -> None:
    """Make every score report name F's bytes as they are now (the F file was rebuilt on purpose)."""
    for stem in (SPY, SIZE, NAIVE, "baselines"):
        edit_report(
            scores_file(root, case, stem).with_suffix(".report.json"),
            features_sha256=sha256(features_file(root, case)),
        )


def touch_features(root: Path, case: Case) -> None:
    """Same rows, other bytes: F as a later run of stage F might have rewritten it."""
    path = features_file(root, case)
    table = pq.read_table(path)
    pq.write_table(table.replace_schema_metadata({"touched": "yes"}), path)
    assert (
        sha256(path)
        != json.loads(
            scores_file(root, case, SPY).with_suffix(".report.json").read_text("utf-8")
        )["features_sha256"]
    )


def test_strata_read_of_an_f_that_is_not_the_reports_generation_raises_naming_features_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """F rebuilt after S ran: the reports name the old bytes, so the subclass read is refused,
    before the label is read (every S2c report and S1 name one ``features_sha256``)."""
    root, case = amide_root
    touch_features(root, case)
    spy.calls.clear()
    fail_with(root, case, spy, "features_sha256")


def test_strata_read_of_an_f_rewritten_while_it_is_read_raises_naming_features_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The hash before the read is the reports'; F is rebuilt during the read, so the hash after
    it is not. Both pyarrow and pandas readers are hooked: the read may go through either."""
    root, case = amide_root
    target = features_file(root, case)
    real_pandas, real_arrow = pd.read_parquet, pq.read_table
    done: list[bool] = []

    def rebuild_once(file: Any) -> None:
        if str(file) == str(target) and not done:
            done.append(True)
            whole = real_arrow(target)
            pq.write_table(whole.replace_schema_metadata({"touched": "yes"}), target)

    def read_parquet(file: Any, *args: Any, **kwargs: Any) -> Any:
        table = real_pandas(file, *args, **kwargs)
        rebuild_once(file)
        return table

    def read_table(file: Any, *args: Any, **kwargs: Any) -> Any:
        table = real_arrow(file, *args, **kwargs)
        rebuild_once(file)
        return table

    monkeypatch.setattr(pd, "read_parquet", read_parquet)
    monkeypatch.setattr(pq, "read_table", read_table)
    fail_with(root, case, spy, "features_sha256")
    assert done == [True]
    assert not report_path(root, case).exists()


def test_a_scored_amine_with_a_null_subclass_raises_naming_subclass_and_the_key(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """b2 is scored and F has no subclass for it: a stratum "None" would hide the gap."""
    root, case = amide_root
    rewrite(
        features_file(root, case),
        lambda t: t.assign(subclass=t["subclass"].where(t["key_stereo"] != "b2")),
    )
    rebind_features(root, case)
    spy.calls.clear()
    fail_with(root, case, spy, "(?s)(?=.*subclass)(?=.*b2)")


def test_a_null_subclass_on_a_compound_that_is_not_a_scored_amine_is_not_refused(
    amide_root: tuple[Path, Case],
) -> None:
    """The acids and the unscored a3 carry no subclass in F; only role B of a scored row matters."""
    root, case = amide_root
    assert pq.read_table(features_file(root, case))["subclass"].null_count >= 3
    assert set(run(root, case)["strata"]) == {"aniline", "aliphatic_primary"}


# --- no NaN in a report -----------------------------------------------------------------------


def no_nan(text: str) -> dict[str, Any]:
    """Parse a report, refusing the NaN, Infinity and -Infinity that json.dumps writes by default."""

    def refuse(constant: str) -> None:
        raise ValueError(f"the report holds {constant}, which is not JSON")

    parsed: dict[str, Any] = json.loads(text, parse_constant=refuse)
    return parsed


def test_a_stratum_without_a_condition_holding_both_outcomes_reports_null_not_nan(
    tmp_path: Path,
) -> None:
    """Every b2 row is a failure: the aliphatic_primary stratum has no usable condition, so its
    measure is undefined. aniline is untouched. The whole set still has both outcomes."""
    root, case = tmp_path / "derived", amide()
    case.labels = [
        (condition, a, b, label and b != "b2", scored)
        for condition, a, b, label, scored in case.labels
    ]
    write_case(root, case)
    module = importlib.import_module("evaluate")
    module.main([case.name, str(root), "--validation", case.bench])
    report = no_nan(report_path(root, case).read_text(encoding="utf-8"))
    stratum = report["strata"]["aliphatic_primary"]
    assert set(stratum["models"]) == {SPY, SIZE, NAIVE, "B1", "B7"}
    for model in stratum["models"].values():
        assert model == {"value": None, "n_conditions": 0}
    assert stratum["rows"] == 5
    assert report["strata"]["aniline"]["models"][SPY]["value"] == pytest.approx(1.0)


# --- S1's label-free numbers are copied (piece D2) --------------------------------------------


def test_report_copies_mean_heavy_atoms_and_adversarial_from_s1_unchanged(
    amide_root: tuple[Path, Case],
) -> None:
    root, case = amide_root
    report = run(root, case)
    assert report["mean_heavy_atoms"] == MEAN_HEAVY_ATOMS
    assert report["adversarial"] == adversarial_for(case)


def test_jacs25_report_copies_its_roles_adversarial_from_s1(
    jacs_root: tuple[Path, Case],
) -> None:
    root, case = jacs_root
    report = run(root, case)
    assert set(report["adversarial"]) == {"electrophile", "amine"}
    assert report["adversarial"] == adversarial_for(case)
    assert report["mean_heavy_atoms"] == MEAN_HEAVY_ATOMS


# --- one generation of labels, across the stages (Codex review, 2026-12-01) -------------------


def test_labels_file_replaced_between_the_snapshot_and_the_structure_read_raises_before_the_label(
    amide_root: tuple[Path, Case], spy: ReadSpy, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The structure read (``platepu.score.sets.read_validation``) sees the new file; only a column
    nobody reads moved, so only the comparison with the snapshot can notice, before any label parse."""
    root, case = amide_root
    from platepu.score import sets

    real = sets.read_validation
    path = labels_file(root, case)
    # The replacement is built before the run, so the spy sees only the run's own reads.
    other = path.with_name("other.parquet")
    pd.read_parquet(path).assign(conversion_mean=99.0).to_parquet(other)
    replacement = other.read_bytes()
    other.unlink()
    spy.calls.clear()

    def read_then_replace(*args: Any, **kwargs: Any) -> Any:
        table = real(*args, **kwargs)
        path.write_bytes(replacement)
        return table

    monkeypatch.setattr(sets, "read_validation", read_then_replace)
    fail_with(root, case, spy, "changed while the run read it")
    assert not report_path(root, case).exists()


def test_labels_report_naming_another_table_raises_naming_table_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    edit_report(
        labels_file(root, case).with_suffix(".report.json"), table_sha256="9" * 64
    )
    fail_with(root, case, spy, "table_sha256")


def test_labels_report_without_table_sha256_raises_naming_table_sha256(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    report = labels_file(root, case).with_suffix(".report.json")
    data = json.loads(report.read_text(encoding="utf-8"))
    del data["table_sha256"]
    report.write_text(json.dumps(data), encoding="utf-8")
    fail_with(root, case, spy, "table_sha256")


def test_s1_scored_other_labels_than_the_snapshot_raises_naming_labels_and_baselines(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    report = scores_file(root, case, "baselines").with_suffix(".report.json")
    labels = json.loads(report.read_text(encoding="utf-8"))["labels"]
    edit_report(report, labels=labels | {"sha256": "9" * 64})
    fail_with(root, case, spy, r"(?s)(?=.*labels)(?=.*baselines)")


def test_labels_rewritten_after_both_stages_ran_raises_before_the_label_is_read(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """A labels file that is no longer the one benchmark.py wrote and S1 scored."""
    root, case = amide_root
    path = labels_file(root, case)
    pd.read_parquet(path).assign(conversion_mean=99.0).to_parquet(path)
    spy.calls.clear()
    fail_with(root, case, spy, "table_sha256")


def test_a_missing_labels_report_is_not_the_first_error_when_a_score_check_fails(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    """labels.report.json holds outcome-derived shares; it is read only after the label-free checks."""
    root, case = amide_root
    labels_file(root, case).with_suffix(".report.json").unlink()
    rewrite(
        scores_file(root, case, SPY),
        lambda t: t.drop(t.index[(t["score_set"] == "validation")][0]),
    )
    fail_with(root, case, spy, SPY)


def test_a_missing_labels_report_is_not_the_first_error_when_a_row_check_fails(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    labels_file(root, case).with_suffix(".report.json").unlink()
    path = labels_file(root, case)
    pd.concat([pd.read_parquet(path)] * 2, ignore_index=True).to_parquet(path)
    spy.calls.clear()
    fail_with(root, case, spy, "c1")


def test_a_missing_labels_report_is_not_the_first_error_when_a_stratum_check_fails(
    amide_root: tuple[Path, Case], spy: ReadSpy
) -> None:
    root, case = amide_root
    labels_file(root, case).with_suffix(".report.json").unlink()
    rewrite(features_file(root, case), lambda t: t[t["key_stereo"] != "b2"])
    rebind_features(root, case)
    fail_with(root, case, spy, "b2")


# --- an undefined pair-level AUC does not stop stage E ----------------------------------------


def test_every_pair_positive_on_some_condition_gives_a_null_pair_level_and_a_full_report(
    tmp_path: Path,
) -> None:
    """c1 makes a1b1, a1b2 positive, c2 makes a2b1, a2b2 positive: every pair is positive somewhere,
    so no negative pair is left to rank, while each condition still holds both outcomes
    (spy: c1 AUC 1, c2 AUC 0, primary 1/2)."""
    root, case = tmp_path / "derived", amide()
    case.labels = [
        ("c1", "a1", "b1", True, True), ("c1", "a1", "b2", True, True),
        ("c1", "a2", "b1", False, True), ("c1", "a2", "b2", False, True),
        ("c2", "a2", "b1", True, True), ("c2", "a2", "b2", True, True),
        ("c2", "a1", "b1", False, True), ("c2", "a1", "b2", False, True),
    ]  # fmt: skip
    write_case(root, case)
    module = importlib.import_module("evaluate")
    module.main([case.name, str(root), "--validation", case.bench])
    report = no_nan(report_path(root, case).read_text(encoding="utf-8"))
    assert set(report["pair_level"]) == {SPY, SIZE, NAIVE, "B1", "B7"}
    assert all(value is None for value in report["pair_level"].values())
    assert report["models"][SPY]["value"] == pytest.approx(0.5)
    assert report["beat"]["model"] == SPY
