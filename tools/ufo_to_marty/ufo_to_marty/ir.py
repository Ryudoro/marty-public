from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass(slots=True)
class ParameterIR:
    name: str
    nature: str
    type: str
    value: Any
    texname: str = ""
    lhablock: str | None = None
    lhacode: list[int] | None = None


@dataclass(slots=True)
class ParticleIR:
    name: str
    antiname: str
    pdg_code: int
    spin: int
    color: int
    mass: str
    width: str
    texname: str = ""
    antitexname: str = ""
    charge: float = 0.0
    selfconjugate: bool = False
    ghost_number: int = 0
    lepton_number: int = 0
    goldstone: bool = False
    line: str | None = None


@dataclass(slots=True)
class CouplingIR:
    name: str
    value: str
    order: dict[str, int] = field(default_factory=dict)


@dataclass(slots=True)
class LorentzIR:
    name: str
    spins: list[int]
    structure: str


@dataclass(slots=True)
class VertexCouplingIR:
    color_index: int
    lorentz_index: int
    coupling: str


@dataclass(slots=True)
class VertexIR:
    name: str
    particles: list[str]
    color: list[str]
    lorentz: list[str]
    couplings: list[VertexCouplingIR]


@dataclass(slots=True)
class DecayChannelIR:
    daughters: list[str]
    value: str


@dataclass(slots=True)
class DecayIR:
    name: str
    particle: str
    partial_widths: list[DecayChannelIR]


@dataclass(slots=True)
class ModelIR:
    source: str
    particles: list[ParticleIR]
    parameters: list[ParameterIR]
    couplings: list[CouplingIR]
    lorentz: list[LorentzIR]
    vertices: list[VertexIR]
    decays: list[DecayIR] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
