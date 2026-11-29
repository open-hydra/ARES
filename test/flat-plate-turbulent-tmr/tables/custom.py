"""The real fluid of tables/input.ini (ATLAS GPB, thermo = custom): air as a calorically perfect gas with a constant
viscosity, the gas of the MOSE case (test/common/Air-viscous of MOSE, which ATLAS GPB writes for an ideal gas Air with
gamma = 1.4, R = 287 and mil = 1.1858685985e-5, Pr = 0.72; MOSE takes R from its molar mass):

  cp = 1004.5 J/(kg K)                          the Cp column of Air-viscous/thermo.dat
  R  = Runiv / 28.970418 = 286.99837 J/(kg K)   the molar mass of Air-viscous/phase.txt, Runiv of FLINT
  mu = 1.1858686e-5 Pa s, k = 0.016544513989 W/(m K)   Air-viscous/transport.dat (k = mu cp / 0.72)

The class is the PerfectGas of the ATLAS documentation (databases/thermodynamics/custom.md). GPB shifts h and s to zero
at (Tmin, pmin).
"""
import numpy as np

from custom_classes import RealFluid

RUNIV = 8314.46261815324                 # J/(kmol K), Runiv of FLINT (CODATA 2018)


class PerfectGas(RealFluid):
    """A calorically perfect gas: the equation of state, for any R, cp, mu, k."""

    def __init__(self, name, R, cp, mu, k, T_ref=298.15, p_ref=1.0e5):
        super().__init__(name)
        self.R, self.cp, self.mu, self.k = R, cp, mu, k
        self.T_ref, self.p_ref = T_ref, p_ref

    def entropy(self, T, p):
        return self.cp * np.log(T / self.T_ref) - self.R * np.log(p / self.p_ref)

    def reference(self, T, p):
        return self.cp * T, self.entropy(T, p)

    def state(self, h, p):
        T = h / self.cp
        rho = p / (self.R * T)
        gamma = self.cp / (self.cp - self.R)
        return {"T": T, "rho": rho,
                "drho_dT": -rho / T,                   # at constant p
                "drho_dh": -rho / (self.cp * T),       # at constant p
                "drho_dp": 1.0 / (self.R * T),         # at constant h
                "cp": self.cp, "s": self.entropy(T, p), "mu": self.mu, "k": self.k,
                "a": np.sqrt(gamma * self.R * T)}


Air = PerfectGas("Air", R=RUNIV / 28.970418, cp=1004.5, mu=1.1858686e-5, k=0.016544513989)
