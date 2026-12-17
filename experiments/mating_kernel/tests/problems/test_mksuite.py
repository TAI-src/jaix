import pytest
from jaix.env.utils.problem.cobi_problem import CobiProblem
from jaix.env.utils.problem.re_problem.reproblem_adapter import (
    REProblem,
)

from mating_kernel.problems.mk_suite import MKSuite, MKSuiteConfig
from mating_kernel.problems.mo_tracking import MOTrackingMixin
from mating_kernel.problems.problem_info import ProblemInfo
from mating_kernel.problems.cobi_configs import names as cobi_names


def test_re_problem_list():
    data = MKSuite.re_problem_list(constrained=False)
    problems = [problem for problem, _ in data]
    configs = [config for _, config in data]
    assert isinstance(problems, list)
    assert len(problems) == 16
    assert all(isinstance(p, REProblem) for p in problems)
    for i in range(16):
        problem = REProblem(configs[i], inst=i)
        pinfo = ProblemInfo.from_problem(problem)
        pinfo2 = ProblemInfo.from_problem(problems[i])
        assert pinfo.uuid == pinfo2.uuid


def test_cobi_problem_list():
    data = MKSuite.cobi_problem_list()
    problems = [problem for problem, _ in data]
    assert isinstance(problems, list)
    assert len(problems) == 7
    assert all(hasattr(p, "name") for p in problems)
    assert problems[0].name == "cobi_lin"
    # Quick integration test to ensure that the name is override is passed on
    pinfo = ProblemInfo.from_problem(problems[0])
    assert pinfo.uuid == "cobi_lin"
    assert all(isinstance(p, CobiProblem) for p in problems)
    for i in range(7):
        pinfo2 = ProblemInfo.from_problem(problems[i])
        assert cobi_names[i] == pinfo2.uuid


@pytest.mark.parametrize(
    "cobi, re, constrained, num_objectives",
    [
        (True, True, False, None),
        (True, False, False, None),
        (False, True, False, None),
        (True, True, True, None),
        (True, True, False, [2]),
        (True, True, False, [2, 3]),
    ],
)
def test_generate_problem_list(cobi, re, constrained, num_objectives):
    data = MKSuite.generate_problem_list(cobi, re, constrained, num_objectives)
    problems = [problem for problem, _ in data]
    assert isinstance(problems, list)
    if cobi:
        if not re:
            assert all(isinstance(p, CobiProblem) for p in problems)
        else:
            assert any(isinstance(p, CobiProblem) for p in problems)
    if re:
        if not cobi:
            assert all(isinstance(p, REProblem) for p in problems)
        else:
            assert any(isinstance(p, REProblem) for p in problems)
    if num_objectives is not None:
        assert all(p.num_objectives in num_objectives for p in problems)


def test_init():
    config = MKSuiteConfig(cobi=True, re=True, constrained=False, num_objectives=None)
    mk_suite = MKSuite(config)
    assert hasattr(mk_suite, "_problems")
    assert hasattr(mk_suite, "problem_info_list")
    assert hasattr(mk_suite, "problem_id_map")
    assert len(mk_suite.problem_id_map) == len(mk_suite._problems)
    assert len(mk_suite._problems) == 23  # 7 Cobi + 16 RE problems
    assert mk_suite.problem_id_map["cobi_lin"]["info"].uuid == "cobi_lin"
    pindex = mk_suite.problem_id_map["cobi_lin"]["pindex"]
    assert isinstance(mk_suite._problems[pindex][0], CobiProblem)


@pytest.mark.parametrize("i, tracked", zip(range(23), [True, False]))
def test_get_problem_by_uuid(i: int, tracked: bool):
    config = MKSuiteConfig(cobi=True, re=True, constrained=False, num_objectives=None)
    mk_suite = MKSuite(config)
    pinfo = mk_suite.problem_info_list[i]
    problem = mk_suite.get_problem_by_uuid(pinfo.uuid, tracked=tracked)
    if tracked:
        assert isinstance(problem, MOTrackingMixin)
        assert isinstance(problem, (CobiProblem, REProblem))
    else:
        assert not isinstance(problem, MOTrackingMixin)
        assert isinstance(problem, (CobiProblem, REProblem))
    pinfo2 = ProblemInfo.from_problem(problem)
    inst: int = pinfo2.inst if pinfo2.inst is not None else -1
    assert pinfo.uuid == pinfo2.uuid or cobi_names[inst] == pinfo.uuid
