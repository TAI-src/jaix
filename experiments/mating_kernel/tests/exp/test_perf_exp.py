from pathlib import Path
from mating_kernel.exp.utils.factory import ResultsConfig
import pytest
import pandas as pd
from jaix.env.utils.problem.re_problem.reproblem_adapter import (
    REProblem,
    REProblemConfig,
)
from cocoviz import ResultSet

from mating_kernel.exp.perf_exp import PerfExperiment
from mating_kernel.exp.utils.batch import Batch
from mating_kernel.problems.mo_tracking import make_tracked
from mating_kernel.pymoo.parser.reproduction_parser import ReproductionParser
from mating_kernel.pymoo.recording_callback import recursive_getattr
from mating_kernel.problems.mk_suite import MKSuite, MKSuiteConfig
import random


def get_suite_pinfo(cobi=True, re=True, constrained=False):
    suite_config = MKSuiteConfig(cobi=cobi, re=re, constrained=constrained)
    suite = MKSuite(suite_config)
    p_id = random.choice(list(suite.problem_id_map.keys()))
    pinfo = suite.problem_id_map[p_id]["info"]
    return suite, pinfo


def test_parsing(tmp_path):
    # Test parser together with the parse base experiment
    config, filter_bids = PerfExperiment.parse_args(
        [
            "--cobi",
            "--reps",
            "5",
            "--num_batches",
            "1",
            "--seed",
            "123",
            "--out_dir",
            str(tmp_path / "results"),
            "--nth",
            "0",
            "1",
            "--pref_model",
            "random",
            "default",
            "--n_gen",
            "1000",
            "--num_candidates",
            "3",
            "1",
        ]
    )
    assert config.suite_config.cobi is True
    assert config.reps == 5
    assert config.num_batches == 1
    assert config.seed == 123
    assert config.out_dir == tmp_path / "results"
    assert config.settings == {
        "alg_name": ["NSGA2"],
        "pref_model": ["random", "default"],
        "n_gen": [1000],
        "num_candidates": [3, 1],
        "candidate_pressure": [2],
        "num_oracle_simulations": [30],
        "kernel": [False],
        "abs": [False],
        "rel_fit": [False],
        "state": [False],
        "age": [False],
        "no_x": [False],
    }
    assert filter_bids == [0, 1]


def test_get_alg_class():
    alg_class = PerfExperiment.get_alg_class("NSGA2")
    from pymoo.algorithms.moo.nsga2 import NSGA2

    assert alg_class == NSGA2

    try:
        PerfExperiment.get_alg_class("UnsupportedAlg")
    except ValueError as e:
        assert str(e) == "Unsupported algorithm: UnsupportedAlg"
    else:
        raise AssertionError("Expected get_alg_class to reject unsupported algorithm")


@pytest.mark.parametrize("pref_model", ["default", "random", "oracle", "ornament"])
def test_get_recorded_alg(pref_model):
    re_problem = REProblem(REProblemConfig(), inst=0)
    algorithm = PerfExperiment.get_recorded_alg(
        algorithm_name="NSGA2",
        pref_model=pref_model,
        pref_params={"num_oracle_simulations": 5, "kernel": True, "abs": False},
        candidate_pressure=2,
        num_candidates=3,
        algorithm_params={"pop_size": 5},
        record_args=ReproductionParser.record_args,
        record_attributes=ReproductionParser.record_attributes,
        problem=re_problem,
    )
    from pymoo.algorithms.moo.nsga2 import NSGA2

    assert isinstance(algorithm, NSGA2)
    if pref_model != "default":
        assert hasattr(algorithm.mating, "pref_model")
        assert algorithm.mating.pref_model is not None

    assert algorithm.pop_size == 5
    record_ret = ReproductionParser.record_retrieval
    for attr in record_ret:
        attr = recursive_getattr(algorithm, attr)
        # if the value has retrieve_records method, this means that it has been instrumented correctly
        # and we will be able to retrieve the values later
        assert attr is not None and hasattr(attr, "retrieve_records")


@pytest.mark.parametrize("pref_model", ["default", "random", "oracle", "ornament"])
def test_run_instrumented_pymoo(pref_model):
    tracked_REProblem = make_tracked(REProblem)
    problem = tracked_REProblem(REProblemConfig(), inst=0)
    result, record_stats = PerfExperiment.run_instrumented_pymoo(
        problem=problem,
        algorithm_name="NSGA2",
        pref_model=pref_model,
        pref_params={"num_oracle_simulations": 5, "kernel": True, "abs": False},
        num_candidates=3,
        candidate_pressure=2,
        n_gen=5,
        algorithm_params={"pop_size": 10},
        seed=123,
    )
    assert result is not None
    assert isinstance(record_stats, pd.DataFrame)


@pytest.mark.parametrize("pref_model", ["default", "random", "oracle", "ornament"])
def test_run_batch(tmp_path, pref_model):
    suite, pinfo = get_suite_pinfo(cobi=True, re=True, constrained=False)
    batch = Batch(
        name="test_batch",
        alg_name="NSGA2",
        pref_model=pref_model,
        n_gen=5,
        seed=123,
        pid=pinfo.uuid,
        sid=0,
        pinfo=pinfo,
        parent_dir=tmp_path,
        num_candidates=3,
        candidate_pressure=2,
        num_oracle_simulations=1,
        kernel=True,
        abs=True,
        rel_fit=True,
        state=False,
        age=True,
        no_x=False,
    )
    batch_cpy = batch.model_copy()
    result_files = PerfExperiment._run_batch(batch, suite=suite)
    assert len(result_files) == 3
    result_file, record_stats_file, archive_file = result_files
    assert Path(result_file).exists()
    assert Path(record_stats_file).exists()
    assert Path(archive_file).exists()
    # check that the batch and problem are not modified
    assert batch == batch_cpy


@pytest.mark.parametrize("pref_model", ["default", "random", "oracle", "ornament"])
def test_post_process_batches(tmp_path, pref_model):
    suite, pinfo = get_suite_pinfo(cobi=True, re=True, constrained=False)
    batches = []
    for i in range(3):
        batch = Batch(
            alg_name="NSGA2",
            pref_model=pref_model,
            n_gen=3,
            seed=123 + i,
            pid=pinfo.uuid,
            sid=0,
            rep=i,
            pinfo=pinfo,
            parent_dir=tmp_path,
            num_candidates=3,
            candidate_pressure=2,
            num_oracle_simulations=1,
            kernel=True,
            abs=False,
            rel_fit=False,
            state=False,
            age=False,
            no_x=False,
        )
        print(batch.pid)
        PerfExperiment._run_batch(batch, suite=suite)
        batches.append(batch)
    merged_files = PerfExperiment._post_process_batches(batches)
    assert len(merged_files) == 1
    assert len(merged_files[0]) == 4  # record_stats + 3 pq files
    merged_file = merged_files[0][
        -1
    ]  # the merged record_stats file is the last one in the list
    assert Path(merged_file).exists()
    merged_df = pd.read_csv(merged_file)
    assert (
        len(merged_df) >= 3 * 1 * 100
    )  # 3 batches * 2 generation * 100 (at least) offspring per generation
    assert "seed" in merged_df.columns
    unique_seeds = merged_df["seed"].unique()
    assert set(unique_seeds) == {123, 124, 125}  # seeds used in the batches

    # Check out the pq files
    pq_files = merged_files[0][:-1]  # all but the last file are pq files
    res_set = ResultSet.from_directory(tmp_path)
    for i, res in enumerate(res_set):
        assert Path(pq_files[i]).exists()
        assert res.batch.seed == 123 + i


def simulate_pp(out_path):
    input_dirs = []
    suite, _ = get_suite_pinfo(cobi=True, re=True, constrained=False)
    for pref_model in ["default", "random", "oracle", "ornament"]:
        pdir = out_path / pref_model
        input_dirs.append(pdir)
        for instance in range(2):
            pinfo = suite.problem_info_list[instance]
            batches = []
            for i in range(3):
                batch = Batch(
                    alg_name="NSGA2",
                    pref_model=pref_model,
                    n_gen=3,
                    seed=123 + i,
                    pid=pinfo.uuid,
                    sid=0,
                    rep=i,
                    pinfo=pinfo,
                    parent_dir=pdir,
                    num_candidates=3,
                    candidate_pressure=2,
                    num_oracle_simulations=1,
                    kernel=True,
                    abs=False,
                    rel_fit=False,
                    state=False,
                    age=False,
                    no_x=False,
                )
                PerfExperiment._run_batch(batch, suite=suite)
                batches.append(batch)
            PerfExperiment._post_process_batches(batches)
    return input_dirs


def test_get_result_set(tmp_path):
    input_dirs = simulate_pp(tmp_path)
    res_set = PerfExperiment.get_result_set(input_dirs)
    assert len(res_set) == 2 * 4 * 3  # 2 problems, 4 pref_models, 3 reps
    # check that the algorithm names are correct (i.e. the folder names)
    for algo, by_algo in res_set.by_algorithm():
        assert algo in ["default", "random", "oracle", "ornament"]
        assert len(by_algo) == 2 * 3  # 2 problems, 3 reps


def test_produce_results(tmp_path):
    input_dirs = simulate_pp(tmp_path)
    config = ResultsConfig(input_dirs=input_dirs, out_dir=tmp_path / "results")
    plots = PerfExperiment._produce_results(config)
    assert len(plots) == 2 * len(
        PerfExperiment.INDICATOR_SPECS
    )  # 2 different problems, each with the number of indicator specs
    for plot in plots:
        assert Path(plot).exists()
