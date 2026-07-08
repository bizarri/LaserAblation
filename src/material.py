"""
Material properties for the laser-ablation model.

Usage
-----
    bgo = Material.from_toml("config/material.toml")
    n, hv = bgo.multiphoton_order(800)
"""

import math
import tomllib
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Material:
    name: str
    formula: str
    bandgap_crystalline_eV: float
    bandgap_amorphous_eV: float
    density_g_cm3: float
    melting_point_K: float
    specific_heat_capacity_J_gK: float
    thermal_conductivity_W_cmK: float

    # ------------------------------------------------------------------
    # Derived properties
    # ------------------------------------------------------------------

    @property
    def thermal_diffusivity_cm2_s(self) -> float:
        """Thermal diffusivity alpha = kappa / (rho * cp) [cm^2/s]."""
        return self.thermal_conductivity_W_cmK / (
            self.density_g_cm3 * self.specific_heat_capacity_J_gK
        )

    # ------------------------------------------------------------------
    # Multiphoton absorption
    # ------------------------------------------------------------------

    def multiphoton_order(self, wavelength_nm: float, bandgap_eV: float | None = None):
        """
        Minimum number of photons required to bridge the bandgap.

        Parameters
        ----------
        wavelength_nm : float
            Laser wavelength in nanometres.
        bandgap_eV : float, optional
            Bandgap to use (defaults to crystalline value).
            Pass ``material.bandgap_amorphous_eV`` to check the
            incubation-amorphised case.

        Returns
        -------
        n : int
            Smallest integer >= bandgap / photon_energy.
        photon_eV : float
            Single-photon energy at this wavelength.
        """
        if bandgap_eV is None:
            bandgap_eV = self.bandgap_crystalline_eV
        hc_eV_nm = 1239.84193
        photon_eV = hc_eV_nm / wavelength_nm
        n = int(math.ceil(bandgap_eV / photon_eV))
        return n, photon_eV

    # ------------------------------------------------------------------
    # TOML loader
    # ------------------------------------------------------------------

    @classmethod
    def from_toml(cls, path: str | Path):
        """Load material properties from a TOML file."""
        with open(path, "rb") as f:
            data = tomllib.load(f)
        return cls(
            name=data["info"]["name"],
            formula=data["info"]["formula"],
            bandgap_crystalline_eV=data["bandgap"]["crystalline_eV"],
            bandgap_amorphous_eV=data["bandgap"]["amorphous_eV"],
            density_g_cm3=data["density"]["g_cm3"],
            melting_point_K=data["thermal"]["melting_point_K"],
            specific_heat_capacity_J_gK=data["thermal"][
                "specific_heat_capacity_J_gK"
            ],
            thermal_conductivity_W_cmK=data["thermal"][
                "thermal_conductivity_W_cmK"
            ],
        )
