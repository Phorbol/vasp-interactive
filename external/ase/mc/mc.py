"""Molecular Dynamics."""

import warnings
import numpy as np
from ase.optimize.optimize import Dynamics
from ase.mc.logger import MCLogger
from ase.parallel import world, DummyMPI
from ase.io.trajectory import Trajectory
from ase import units
from ase.calculators.calculator import all_properties
from ase.calculators.singlepoint import SinglePointCalculator


class MonteCarlo(Dynamics):
    """Base-class for all MC classes."""

    def __init__(
        self,
        atoms,
        moveset,
        dft_calc,
        trajectory=None,
        logfile=None,
        loginterval=1,
        communicator=world,
        rng=None,
        wrap_atoms=False,
        nep=False,
        **kwargs
    ):
        """The Monte Carlo object.

        Parameters:

        atoms: Atoms object
            The Atoms object to operate on. Can either be a list (Gibbs ensemble) or a single Atoms object

        moveset: Moveset object
            The Moveset object used to control MC moves.

        dft_calc: ASE calculator object
            Calculator intended to perform DFT calculations. We pass it in this way to
            keep from doing more calculations than neccessary and also for not running multiple instances of a
            calculator at once

        trajectory: Trajectory object or str
            Attach trajectory object.  If *trajectory* is a string a
            Trajectory will be constructed.  Use *None* for no
            trajectory. If running in the GE, then the trajectory file will be prefixed by the box index.

        logfile: file object or str (optional)
            If *logfile* is a string, a file with that name will be opened.
            Use '-' for stdout.

        loginterval: int (optional)
            Only write a log line for every *loginterval* time steps.
            Default: 1

        rng: RNG object (optional)
            Random number generator, by default numpy.random.  Must have a
            standard_normal method matching the signature of
            numpy.random.standard_normal.

        communicator: MPI communicator (optional)
            Communicator used to distribute random numbers to all tasks.
            Default: ase.parallel.world. Set to None to disable communication.

        """

        # We need to set the calculator at first for when Dynamics get's initialized
        self.gibbs = isinstance(atoms, list)
        self.nep = nep
        if self.gibbs:
            atoms[0].calc = dft_calc
            Dynamics.__init__(self, atoms, logfile=None, trajectory=None)
            self.potential_energy = atoms[0].get_potential_energy()
            self.natoms = len(atoms[0])

            self.last_accepted_config = []
            self.calculator_results = []

            for box_idx in len(atoms):
                atoms[box_idx].calc = dft_calc
                _ = atoms[box_idx].get_potential_energy()

                self.last_accepted_config.append(
                    self.copy_with_properties(
                        atoms[box_idx], atoms[box_idx].calc.results
                    )
                )

                self.calculator_results.append(atoms[box_idx].calc.results)

        else:
            atoms.calc = dft_calc
            Dynamics.__init__(self, atoms, logfile=None, trajectory=None)
            if self.nep:
                dft_calc.calculate_to_ase(atoms)
            self.potential_energy = atoms.get_potential_energy()
            self.natoms = len(atoms)
            self.last_accepted_config = self.copy_with_properties(
                atoms, atoms.calc.results
            )
            self.calculator_results = atoms.calc.results

        self.moveset = moveset
        self.max_steps = None
        self.dft_calc = dft_calc
        self.trajectory = trajectory
        self.loginterval = loginterval
        self.wrap_atoms = wrap_atoms

        # Results cannot be none to write to the traj file, to be consistent, define an attribute that just contains 0 values
        self.results_none = {**self.calculator_results}
        tmp = {**self.calculator_results}
        for key, value in tmp.items():
            # Results are either numpy arrays or floats
            if type(value) is np.ndarray:
                self.results_none[key] = np.zeros(value.shape)
            else:
                self.results_none[key] = 0.0

        if communicator is None:
            communicator = DummyMPI()
        self.communicator = communicator
        if rng is None:
            self.rng = np.random
        else:
            self.rng = rng

        # Trajectory is attached here instead of in Dynamics.__init__
        # to respect the loginterval argument.

        # Cannot do trajectories in the usual way, because of when moves are rejected,
        # We don't want to have to repeat a calculation and we want the previous configuration saved to the file.

        """
        if trajectory is not None:
            if isinstance(trajectory, str):
                mode = "a" if append_trajectory else "w"
                trajectory = self.closelater(
                    Trajectory(trajectory, mode=mode, atoms=atoms)
                )
            self.attach(trajectory, interval=loginterval)
        """

        if logfile:
            logger = self.closelater(MCLogger(dyn=self, logfile=logfile))
            self.attach(logger, loginterval)

    def step(self, energy=None):
        atoms = self.atoms
        atoms.calc = self.dft_calc
        if self.nep:
            self.dft_calc.calculate_to_ase(atoms)
        if len(atoms) == 0:
            energy = 0.0
        elif energy is None:
            energy = atoms.get_potential_energy()

        self.moveset.pick_move(atoms)
        accepted, results = self.moveset.execute_move(atoms, self.calculator_results)

        if results is None:
            energy = 0.0
            results = self.results_none
        else:
            energy = results["energy"]

        self.potential_energy = energy
        self.calculator_results = results
        self.natoms = len(atoms)

        if accepted:
            self.last_accepted_config = self.copy_with_properties(atoms, results)

        if self.wrap_atoms:
            atoms.wrap()

        if self.trajectory is not None:
            if (
                self.last_accepted_config is not None
                and self.nsteps % self.loginterval == 0
            ):
                self.save_to_traj(self.last_accepted_config, self.trajectory)

        return energy

    def todict(self):
        # return {'type': 'monte-carlo',
        #        'mc-type': self.__class__.__name__,
        #        'moveset': self.dt}
        return {"type": "monte-carlo"}

    def irun(self, steps=50):
        """Call Dynamics.irun and adjust max_steps"""
        self.max_steps = steps + self.nsteps
        return Dynamics.irun(self)

    def run(self, steps=50):
        """Call Dynamics.run and adjust max_steps"""
        self.max_steps = steps + self.nsteps

        return Dynamics.run(self)

    def get_nsteps(self):
        return self.nsteps

    def converged(self, *args, **kwargs):
        """MC is 'converged' when number of maximum steps is reached."""
        return self.nsteps >= self.max_steps

    def get_current_move_stats(self):
        return self.moveset.get_current_move_stats()

    def copy_with_properties(self, atoms, results):
        atoms_copy = atoms.copy()
        # Filter results if the calculator is from outside ASE
        keys = list(results)
        for key in keys:
            if not(key in all_properties):
                _ = results.pop(key)
        atoms_copy.calc = SinglePointCalculator(atoms_copy, **results)
        return atoms_copy

    def save_to_traj(self, atoms, filename):
        with Trajectory(filename, mode="a") as traj:
            traj.write(atoms)



class SelfLearningMC(MonteCarlo):
    """
    一个专门实现 SLMC 策略的动力学类。
    它继承自您已有的 MonteCarlo 类，以复用其初始化、日志等功能。
    """
    def __init__(self, atoms, main_calc, eff_calc, proposal_steps=1000, nep=True, moveset_eff=None, **kwargs):
        """
        初始化 SLMC 模拟器。

        Args:
            atoms: ASE Atoms 对象。
            main_calc: 精确的计算器 (H)。
            eff_calc: 近似的、快速的计算器 (Heff)。
            proposal_steps (int): 每次提议新构型时，内部快速模拟器要运行的步数。
            **kwargs: 其他传递给父类 MonteCarlo 的参数 (如 a_parameter, moveset, logfile 等)。
        """
        # 使用 main_calc 初始化父类，父类将把它作为默认计算器
        super().__init__(atoms, dft_calc=main_calc, **kwargs)
        self.dft_calc = main_calc
        self.eff_calc = eff_calc
        self.proposal_steps = proposal_steps
        self.nep = nep
        self.moveset_eff = moveset_eff
        # SLMC的接受准则需要温度
        # 假设温度信息存储在 moveset 或 ensemble 中
        # 为了清晰，我们直接从 kwargs 获取
        if "temperature_K" not in kwargs:
             raise ValueError("SelfLearningMC requires 'temperature_K' for acceptance rule.")
        self.beta = 1.0 / (units.kB * kwargs["temperature_K"])

    def step(self):
        """
        覆写父类的 step 方法，实现 SLMC 的核心逻辑。
        """
        # 1. 计算当前构型 A 的能量
        atoms_A = self.atoms.copy()

        atoms_A.calc = self.dft_calc # self.dft_calc 是 main_calc
        E_A = atoms_A.get_potential_energy()

        atoms_A.calc = self.eff_calc
        if self.nep:
            self.eff_calc.calculate_to_ase(atoms_A)
        E_A_eff = atoms_A.get_potential_energy()

        # 2. 使用 Heff 提议新构型 B
        atoms_B = self.atoms.copy()
        
        # 创建一个临时的、使用 eff_calc 的标准 MonteCarlo 模拟器
        # 复用您已有的 MonteCarlo 类！
        fast_mc_engine = MonteCarlo(
            atoms=atoms_B,
            moveset=self.moveset_eff,
            dft_calc=self.eff_calc,
            logfile='inner.log',
            trajectory='inner.traj',
            nep=False
        )
        fast_mc_engine.run(self.proposal_steps)

        # 3. 计算构型 B 的能量并进行裁决
        # atoms_B 当前的计算器就是 eff_calc
        if self.nep:
            self.eff_calc.calculate_to_ase(atoms_B)
        E_B_eff = atoms_B.get_potential_energy()

        atoms_B.calc = self.dft_calc # 切换到 main_calc
        E_B = atoms_B.get_potential_energy()

        # 4. 应用 SLMC 接受准则
        delta_E_correction = (E_B - E_B_eff) - (E_A - E_A_eff)
        acceptance_prob = min(1.0, np.exp(-self.beta * delta_E_correction))

        self.nsteps += 1 # 手动增加步数计数器

        if random.random() < acceptance_prob:
            print(f"SLMC Step {self.nsteps}: Move ACCEPTED (Prob: {acceptance_prob:.4f})")
            # 更新主模拟器的原子状态
            self.atoms.set_positions(atoms_B.get_positions())
            self.atoms.set_cell(atoms_B.get_cell())
            self.atoms.set_pbc(atoms_B.get_pbc())
            # 更新接受构型，用于写入轨迹
            self.last_accepted_config = self.copy_with_properties(atoms_B, atoms_B.calc.results)
        else:
            print(f"SLMC Step {self.nsteps}: Move REJECTED (Prob: {acceptance_prob:.4f})")
            # 状态不更新，last_accepted_config 保持不变

        # 调用父类的日志和轨迹记录功能（如果需要的话，或者手动处理）
        if self.nsteps % self.loginterval == 0:
            self.log() # 调用父类的 log 方法
            if self.trajectory is not None:
                # 使用您自己的 save_to_traj 方法，它更安全
                self.save_to_traj(self.last_accepted_config, self.trajectory)
