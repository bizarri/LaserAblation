"""
Laser characterisation for the laser-ablation model.

Usage
-----
    laser = LaserConfig.from_toml("config/laser.toml")
    print(laser.pulse_energy_J)
"""

import tomllib
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class LaserConfig:
    description: str
    wavelength_nm: float
    beam_waist_um: float
    pulse_energy_J: float
    repetition_rate_Hz: float
    beam_profile: str = "gaussian"
    super_gaussian_p: float = 2.0

    @property
    def peak_fluence_J_cm2(self):
        """Peak on-axis fluence [J/cm^2] at focus."""
        from src.model import peak_fluence_for_profile
        return peak_fluence_for_profile(self.pulse_energy_J, self.beam_waist_um,
                                        self.beam_profile, self.super_gaussian_p)

    @classmethod
    def from_toml(cls, path: str | Path):
        """Load laser configuration from a TOML file."""
        with open(path, "rb") as f:
            data = tomllib.load(f)
        beam_cfg = data.get("beam", {})
        return cls(
            description=data["info"]["description"],
            wavelength_nm=data["wavelength"]["nm"],
            beam_waist_um=data["focus"]["beam_waist_um"],
            pulse_energy_J=data["pulse"]["energy_uJ"] * 1e-6,
            repetition_rate_Hz=data["pulse"]["repetition_rate_Hz"],
            beam_profile=beam_cfg.get("type", "gaussian"),
            super_gaussian_p=beam_cfg.get("exponent_p", 2.0),
        )
