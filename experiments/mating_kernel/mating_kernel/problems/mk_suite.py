from typing import Any

from ttex.config import Config, ConfigurableObject

from jaix.env.utils.problem.cobi_problem import CobiProblem, CobiProblemConfig
from jaix.env.utils.problem.re_problem.reproblem_adapter import (
    REProblem,
    REProblemConfig,
)
from jaix.env.utils.problem.static_problem import StaticProblem
from mating_kernel.problems.cobi_configs import get_config
from mating_kernel.problems.cobi_configs import names as cobi_names
from mating_kernel.problems.mo_tracking import make_tracked
from mating_kernel.problems.problem_info import ProblemInfo


class MKSuiteConfig(Config):
    def __init__(
        self,
        cobi: bool = True,
        re: bool = True,
        num_objectives: list[int] | None = None,
        constrained: bool = False,
    ):
        super().__init__()
        self.cobi = cobi
        self.re = re
        self.num_objectives = num_objectives
        self.constrained = constrained


tracked_REProblem = make_tracked(REProblem)
tracked_CobiProblem = make_tracked(CobiProblem)


class MKSuite(ConfigurableObject):
    config_class = MKSuiteConfig

    def __init__(self, config: MKSuiteConfig):
        super().__init__(config)
        self._problems: list[tuple[StaticProblem, Config]] = (
            MKSuite.generate_problem_list(
                self.cobi, self.re, self.constrained, self.num_objectives
            )
        )
        self.problem_info_list: list[ProblemInfo] = [
            ProblemInfo.from_problem(p) for p, _ in self._problems
        ]
        self.problem_id_map = {
            pinfo.uuid: {"info": pinfo, "pindex": i}
            for i, pinfo in enumerate(self.problem_info_list)
        }

    def get_pinfo_by_uuid(self, uuid: str) -> ProblemInfo:
        pdata: dict[str, Any] = self.problem_id_map[uuid]
        _, pinfo = int(pdata["pindex"]), pdata["info"]
        return pinfo

    def get_problem_by_uuid(self, uuid: str, tracked: bool = True) -> StaticProblem:
        if uuid not in self.problem_id_map:
            raise ValueError(f"Problem with UUID {uuid} not found.")
        pdata: dict[str, Any] = self.problem_id_map[uuid]
        pindex, pinfo = int(pdata["pindex"]), pdata["info"]
        problem, config = self._problems[pindex]
        if not tracked:
            return problem
        elif pinfo.problem_class == "CobiProblem":
            tracked_problem = tracked_CobiProblem(config, inst=pinfo.inst)
            tracked_problem.name = cobi_names[pinfo.inst]
        elif pinfo.problem_class == "REProblem":
            tracked_problem = tracked_REProblem(config, inst=pinfo.inst)
        else:
            raise ValueError(
                f"Unknown problem class {pinfo.problem_class} for UUID {uuid}."
            )
        return tracked_problem

    @staticmethod
    def re_problem_list(
        constrained: bool = False,
    ) -> list[tuple[REProblem, REProblemConfig]]:
        problem_max_id = 24 if constrained else 16
        configs = [REProblemConfig() for _ in range(problem_max_id)]
        # All non-constrained RE problems are included in the list.
        problems = [REProblem(config, inst=i) for i, config in enumerate(configs)]
        return list(zip(problems, configs))

    @staticmethod
    def cobi_problem_list() -> list[tuple[CobiProblem, CobiProblemConfig]]:
        problem_max_id = 7
        cobi_configs = [get_config(func_id) for func_id in range(problem_max_id)]
        problems = [
            CobiProblem(config, inst=i) for i, config in enumerate(cobi_configs)
        ]
        for p in problems:
            p.name = cobi_names[p.inst]
        return list(zip(problems, cobi_configs))

    @staticmethod
    def generate_problem_list(
        cobi: bool = True,
        re: bool = True,
        constrained: bool = False,
        num_objectives: list[int] | None = None,
    ) -> list[tuple[StaticProblem, Config]]:
        problems: list[tuple[StaticProblem, Config]] = []
        if cobi:
            cobi_problems = MKSuite.cobi_problem_list()
            problems.extend(cobi_problems)
        if re:
            re_problems = MKSuite.re_problem_list(constrained=constrained)
            problems.extend(re_problems)
        if num_objectives is not None:
            problems = [
                (p, c) for p, c in problems if p.num_objectives in num_objectives
            ]
        return problems
