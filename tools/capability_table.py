# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The capability table: what each physics offers in Python, as a JSON document and in Studio.

ROWS below is the one hand-written list. Everything that can drift is checked against the code:

* every document type registered in ``simcase.registry`` belongs to exactly one row, and every
  type a row names is registered;
* every public module of ``galerkin`` (``packages/galerkin/src/galerkin/*.py`` without a leading
  underscore) is named by exactly one row or listed in INFRASTRUCTURE with a reason; private
  modules a row names must exist;
* the Studio column is not written by hand: it is computed from the run tables Studio dispatches
  on (``simcase.studio.run_kinds.RUN_KINDS`` and the 2D route constants in STUDIO_SOURCES);
* every validation link points to an existing page and heading.

The rendered table sits between BEGIN and END in the English and Korean capability pages, and a
short summary with the counts between SUMMARY_BEGIN and SUMMARY_END in the README and the overview
pages.

    python tools/capability_table.py --check   # exit 1 and list every disagreement
    python tools/capability_table.py --write   # rewrite the two tables from ROWS and the code

Importing the Studio modules needs the ``simcase[studio]`` extra (FastAPI).
"""

from __future__ import annotations

import argparse
import importlib
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_markdown_links import FENCE, HEADING, anchors, slug  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
GALERKIN = ROOT / "packages" / "galerkin" / "src" / "galerkin"
PAGES = {
    "en": ROOT / "docs" / "capabilities.md",
    "ko": ROOT / "docs" / "locales" / "ko" / "pages" / "capabilities.md",
}
BEGIN, END = "<!-- capability-table:begin -->", "<!-- capability-table:end -->"
# Pages that carry the generated summary between SUMMARY_BEGIN and SUMMARY_END.
SUMMARY_PAGES = {
    ROOT / "README.md": "en",
    ROOT / "docs" / "overview.md": "en",
    ROOT / "docs" / "locales" / "ko" / "pages" / "overview.md": "ko",
}
MESHLOOM = {"en": ROOT / "docs" / "packages" / "meshloom" / "overview.md",
            "ko": ROOT / "docs" / "locales" / "ko" / "pages" / "packages" / "meshloom" / "overview.md"}
SUMMARY_BEGIN, SUMMARY_END = "<!-- capability-summary:begin -->", "<!-- capability-summary:end -->"

# (module, attribute, how to read it): the document types each Studio route runs.
STUDIO_SOURCES = (
    ("simcase.studio.run_kinds", "RUN_KINDS", "keys"),
    ("simcase.studio.magnetics2d_runs", "TYPES", "items"),
    ("simcase.studio.joule_regions_api", "KINDS", "items"),
    ("simcase.studio.thermal_api", "KIND", "one"),
    ("simcase.studio.transient_thermal_api", "KIND", "one"),
    ("simcase.studio.multiphysics_api", "STUDIO_TYPES", "keys"),
    ("simcase.studio.shell_runs", "TYPES", "items"),
    ("simcase.studio.physics2d_flow", "TYPES", "items"),
    ("simcase.studio.physics2d_conjugate", "TYPES", "items"),
    ("simcase.studio.physics2d_porous", "TYPES", "items"),
    ("simcase.studio.physics2d_semiconductor", "TYPES", "items"),
    ("simcase.studio.physics2d_electrochem", "TYPES", "items"),
    ("simcase.studio.physics2d_contact", "TYPES", "items"),
    ("simcase.studio.physics2d_acoustics", "TYPES", "items"),
    ("simcase.studio.physics2d_species", "TYPES", "items"),
    ("simcase.studio.frame_runs", "TYPES", "items"),
    ("simcase.studio.tracing_runs", "TYPES", "items"),
    ("simcase.studio.physics2d_topology", "TYPES", "items"),
    ("simcase.studio.physics2d_homogenization", "TYPES", "items"),
    ("simcase.studio.physics2d_actuation", "TYPES", "items"),
)
STUDIO_DIR = ROOT / "packages" / "simcase" / "src" / "simcase" / "studio"
# Registered types that Studio's source names without running them, with where and why. Any other
# registered type named in a Studio module but absent from STUDIO_SOURCES is reported: a new Studio
# route needs its run table added above.
STUDIO_NAMED_NOT_RUN = {
    "electric.steady2d": "server.py refuses it on the generic 2D routes",
    "electric.steady3d": "multiphysics_chain3d.py runs it only as a physics of the 3D chain of a multiphysics model",
    "mechanics.elasticity2d": "server.py refuses it on the generic 2D routes",
    "mechanics.thermoelastic2d": "server.py refuses it; multiphysics_api lists it as a compound type it does not run",
    "em.eddy_current_axisymmetric": "server.py refuses it on the generic 2D routes",
    "em.tm0_axisymmetric": "server.py refuses it on the generic 2D routes",
    "em.cavity3d": "server.py and thermal_api.py refuse it (Python and the CLI only)",
    "mechanics.cyclic_modes3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.cyclic_elasticity3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.vibroacoustic_exterior3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.prestressed_harmonic3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.random_vibration3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.response_spectrum3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.cohesive2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "em.transient_electroquasistatic2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "em.electroquasistatic2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "em.transient_electroquasistatic3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "em.electroquasistatic3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.cohesive3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.crack3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "thermal.transient_conjugate2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "thermal.phase_change2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "thermal.phase_change3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.thin_film2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.phase_field_fracture2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.laminate_damage2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "thermal.participating_radiation2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.richards2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.mhd_duct2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.mhd2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "thermal.mhd_duct2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.mhd3d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "mechanics.elastohydrodynamic_contact": "server.py refuses it as a headless kind (Python and the CLI only)",
    "fsi.steady2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "fsi.transient2d": "server.py refuses it as a headless kind (Python and the CLI only)",
    "flow.compressible2d": "server.py refuses it as a headless kind (Python and the CLI only)",
}


@dataclass(frozen=True)
class Row:
    area: str
    en: str
    ko: str
    engine: tuple[str, ...]      # galerkin modules (a leading underscore marks a private one)
    documents: tuple[str, ...]   # simcase document types; empty for Python only
    dimension: str
    time: str                    # steady, transient, modal, frequency (comma separated)
    linearity: str               # linear, nonlinear, or "linear; nonlinear <what>"
    validation: str              # repository path with an optional #anchor
    request: str = ""            # a key of a document that asks for it on another row's types, such as results.fatigue
    keys_of: tuple[str, ...] = ()  # document types of other rows that take this capability by keys of their own
    studio_keys: tuple[str, ...] = ()  # those of keys_of whose Studio page takes these keys


AREAS = {
    "heat": ("Heat", "열"),
    "electric": ("Electric conduction and Joule heating", "전기 전도와 줄 가열"),
    "em": ("Electromagnetics", "전자기"),
    "structures": ("Structures", "구조"),
    "acoustics": ("Acoustics", "음향"),
    "piezo": ("Piezoelectricity", "압전"),
    "fluids": ("Fluids", "유체"),
    "chemistry": ("Chemistry", "화학"),
    "general": ("General", "일반"),
}

G = "docs/packages/galerkin/"
S = "docs/packages/simcase/"

ROWS: tuple[Row, ...] = (
    # Heat
    Row("heat", "Steady heat conduction", "정상 열전도", ("thermal",), ("thermal.steady2d",),
        "2D", "steady", "linear; nonlinear k(T)", G + "thermal_independent_validation.md"),
    Row("heat", "Transient heat conduction", "과도 열전도", ("transient_heat",), ("thermal.transient2d",),
        "2D", "transient", "linear; nonlinear k(T)", G + "transient_heat_validation.md"),
    Row("heat", "Steady heat conduction", "정상 열전도", ("thermal3d",), ("thermal.steady3d",),
        "3D", "steady", "linear; nonlinear k(T), radiation, natural convection", G + "thermal3d.md#validation"),
    Row("heat", "Transient heat conduction", "과도 열전도", ("transient_heat3d",), ("thermal.transient3d",),
        "3D", "transient", "linear; nonlinear k(T), radiation", S + "thermal_transient3d.md#validation"),
    Row("heat", "Radiation in participating media", "참여 매질의 열복사", ("participating_radiation",),
        ("thermal.participating_radiation2d",),
        "2D", "steady", "nonlinear", G + "participating_radiation.md#validation"),
    Row("heat", "Phase change (enthalpy method)", "상변화(엔탈피법)", ("phase_change",), ("thermal.phase_change2d",),
        "2D", "transient", "nonlinear", G + "phase_change.md#validation"),
    Row("heat", "Phase change (enthalpy method)", "상변화(엔탈피법)", ("phase_change3d",), ("thermal.phase_change3d",),
        "3D", "transient", "nonlinear", G + "phase_change3d.md#validation"),
    Row("heat", "Conjugate heat transfer in a given flow", "주어진 유동 속 복합 열전달", ("conjugate_heat",),
        ("thermal.conjugate2d",), "2D", "steady", "linear", S + "conjugate_heat.md#validation"),
    Row("heat", "Conjugate heat transfer in a given flow", "주어진 유동 속 복합 열전달", ("conjugate_heat3d",),
        ("thermal.conjugate3d",), "3D", "steady", "linear", S + "conjugate_heat.md#validation"),
    Row("heat", "Turbulent forced convection in a given RANS flow (experimental)",
        "주어진 RANS 유동 속 난류 강제 대류(실험적)", ("turbulent_heat",), (),
        "2D", "steady", "linear", G + "turbulent_heat.md#validation"),
    Row("heat", "Conjugate heat transfer in a given flow", "주어진 유동 속 복합 열전달", ("transient_conjugate_heat",),
        ("thermal.transient_conjugate2d",), "2D", "transient", "linear", S + "transient_conjugate_heat.md#validation"),
    Row("heat", "Adaptive mesh refinement for steady heat", "정상 열전도 적응 격자 세분", ("adaptive",), (),
        "2D", "steady", "linear", G + "adaptive2d.md#validation"),
    Row("heat", "Adaptive mesh refinement for steady heat", "정상 열전도 적응 격자 세분", ("adaptive3d",), (),
        "3D", "steady", "linear", G + "adaptive3d.md#validation"),
    Row("heat", "State-space model with named inputs and outputs", "입력과 출력에 이름이 있는 상태 공간 모델", ("state_space3d",),
        ("thermal.state_space3d",), "3D", "transient, frequency", "linear", S + "state_space3d.md#validation"),
    Row("heat", "Reduced-basis sweeps of region conductivity", "영역 전도도 축소기저 스윕", ("reduced_basis",), (),
        "2D", "steady", "linear", G + "reduced_basis.md#validation"),
    Row("heat", "Periodic unit cells: effective conductivity and stiffness", "주기 단위 셀: 유효 전도도와 강성",
        ("homogenization",),
        ("mechanics.homogenization2d", "mechanics.homogenization3d", "thermal.homogenization2d",
         "thermal.homogenization3d"), "2D, 3D", "steady", "linear", S + "homogenization.md#validation"),
    # Electric conduction and Joule heating
    Row("electric", "Steady electric conduction", "정상 전기 전도", ("electric",), ("electric.steady2d",),
        "2D", "steady", "linear", G + "electric_steady2d.md#validation-and-limits"),
    Row("electric", "Steady Joule heating", "정상 줄 가열", ("joule_heating", "temperature_joule_heating"),
        ("joule.steady2d", "joule.temperature2d"), "2D", "steady", "linear; nonlinear σ(T)",
        G + "temperature_joule_heating.md#validation"),
    Row("electric", "Steady electric conduction", "정상 전기 전도", ("electric3d",), ("electric.steady3d",),
        "3D", "steady", "linear", S + "electric_steady3d.md#validation"),
    Row("electric", "Steady Joule heating", "정상 줄 가열", ("steady_joule_heat3d",), ("joule.steady3d",),
        "3D", "steady", "linear; nonlinear σ(T)", G + "steady_joule_heat3d.md#validation"),
    Row("electric", "Thermoelectric cooling and generation", "열전 냉각과 발전", ("thermoelectric3d",),
        ("thermoelectric.steady3d",), "3D", "steady", "nonlinear", G + "thermoelectric3d.md#validation"),
    Row("electric", "Thermoelectric cooling and generation", "열전 냉각과 발전", ("transient_thermoelectric3d",),
        ("thermoelectric.transient3d",), "3D", "transient", "nonlinear", G + "thermoelectric3d.md#transients"),
    Row("electric", "Transient Joule heating", "과도 줄 가열", ("transient_joule_heat3d",), ("joule.transient3d",),
        "3D", "transient", "linear; nonlinear σ(T)", S + "joule_transient3d.md#validation"),
    # Electromagnetics
    Row("em", "Waveguide modes and wavelength sweeps", "도파로 모드와 파장 스윕", ("waveguide",), ("em.modes2d",),
        "2D", "modal", "linear", G + "waveguide_formulation.md#8-validation-pointers-and-limitations"),
    Row("em", "Stress-optic waveguide modes", "응력광학 도파로 모드", ("stress_optic",), (),
        "2D", "modal", "linear", G + "stress_optic_modes.md#validation-registered-criteria-and-measured-values"),
    Row("em", "Electrostatics and capacitance", "정전기와 정전용량", ("electrostatics",), ("em.electrostatics2d",),
        "2D, axisymmetric", "steady", "linear", G + "electrostatics.md#validation"),
    Row("em", "Electrostatics and capacitance", "정전기와 정전용량", ("electrostatics3d", "electrostatics3d_open"),
        ("em.electrostatics3d",), "3D", "steady", "linear", G + "electrostatics_3d.md#validation"),
    Row("em", "Electrostatic force on conductors and dielectric bodies", "도체와 유전체가 받는 정전기력",
        ("electrostatic_force",), (), "2D, axisymmetric, 3D", "steady", "linear",
        G + "electrostatic_force.md#validation"),
    Row("em", "Electrostatic actuation, pull-in and natural frequencies of an elastic electrode", "탄성 전극의 정전 구동, 풀인, 고유진동수",
        ("electrostatic_actuation", "_actuation_vibration"), ("em.electrostatic_actuation2d",), "2D", "steady, modal",
        "nonlinear",
        S + "em_electrostatic_actuation2d.md#validation"),
    Row("em", "Electroquasistatics: charge relaxation, lossy dielectrics", "준정전 해석: 전하 이완, 손실 유전체",
        ("electroquasistatic",), ("em.transient_electroquasistatic2d", "em.electroquasistatic2d"), "2D, axisymmetric",
        "transient, frequency", "linear", S + "em_electroquasistatic2d.md#validation-2026-12-24"),
    Row("em", "Electroquasistatics: charge relaxation, lossy dielectrics", "준정전 해석: 전하 이완, 손실 유전체",
        ("electroquasistatic3d",), ("em.transient_electroquasistatic3d", "em.electroquasistatic3d"), "3D",
        "transient, frequency", "linear", S + "em_electroquasistatic3d.md#validation-2026-12-24"),
    Row("em", "Electrostatic actuation, pull-in and natural frequencies of a stiff 3D structure with an initial stress", "초기응력이 있는 단단한 3D 구조의 정전 구동, 풀인, 고유진동수",
        ("electrostatic_actuation3d", "_actuation3d", "_actuation_vibration3d"), (), "3D", "steady, modal", "nonlinear", G + "electrostatic_actuation3d.md#validation"),
    Row("em", "Boundary-element (panel) electrostatics", "경계요소(패널) 정전기", ("panel_electrostatics",), (),
        "3D", "steady", "linear", G + "panel_electrostatics.md#validation"),
    Row("em", "Semiconductor drift-diffusion", "반도체 drift-diffusion", ("semiconductor", "_drift_diffusion"),
        ("semiconductor.steady2d",), "2D", "steady", "nonlinear", G + "semiconductor.md#validation"),
    Row("em", "Charged particles and small spheres with drag in given fields", "주어진 장 속 전하 입자와 항력 입자",
        ("particle_tracing",), ("em.charged_particles3d", "flow.particles3d"), "3D", "transient", "nonlinear", G + "particle_tracing.md#validation"),
    Row("em", "Rays of geometrical optics in regions of given index", "굴절률이 주어진 영역 속 기하광학 광선",
        ("ray_tracing",), ("em.rays3d",), "3D", "—", "nonlinear", G + "ray_tracing.md#validation"),
    Row("em", "Magnetostatics", "정자기", ("magnetostatics",), ("em.magnetostatics2d",),
        "2D, axisymmetric", "steady", "linear; nonlinear B-H", G + "magnetostatics.md#validation"),
    Row("em", "Magnetostatics and eddy currents", "정자기와 와전류", ("magnetostatics3d", "eddy_current3d"),
        ("em.magnetostatics3d", "em.eddy_current3d", "em.moving_conductor3d"), "3D", "steady, frequency", "linear; nonlinear B-H (static)",
        S + "em_magnetic3d.md#validation"),
    Row("em", "Eddy currents and series impedance", "와전류와 직렬 임피던스", ("eddy_current",), ("em.eddy_current2d",),
        "2D", "frequency", "linear", G + "eddy_current.md#validation"),
    Row("em", "Coil impedance over bodies of revolution", "회전체 위 코일 임피던스", ("eddy_current_axisymmetric",),
        ("em.eddy_current_axisymmetric",), "axisymmetric", "frequency", "linear",
        G + "eddy_current_axisymmetric.md#validation"),
    Row("em", "Inductance of a loop current", "루프 전류의 인덕턴스", ("axisymmetric_inductance",), (),
        "axisymmetric", "steady", "linear", G + "axisymmetric_inductance.md#validation"),
    Row("em", "Core loss of a computed magnetic field", "이미 구한 자기장의 철손", ("core_loss",), (),
        "2D, axisymmetric", "post-processing", "—", G + "core_loss.md#validation", request="core_loss"),
    Row("em", "Transient eddy currents", "과도 와전류", ("transient_eddy_current",), ("em.transient_eddy2d",),
        "2D", "transient", "linear", G + "transient_eddy_current.md#validation"),
    Row("em", "Transient eddy currents", "과도 와전류", ("transient_eddy_current3d",), ("em.transient_eddy3d",),
        "3D", "transient", "linear; nonlinear B-H", S + "em_transient_eddy3d.md#validation"),
    Row("em", "Transient eddy currents with an electric circuit", "전기 회로와 결합한 과도 와전류", ("circuit_eddy_current",),
        (), "2D, axisymmetric", "transient", "linear", G + "circuit_eddy_current.md#validation", request="circuit"),
    Row("em", "Transient eddy currents with an electric circuit", "전기 회로와 결합한 과도 와전류", ("circuit_eddy_current3d",),
        (), "3D", "transient", "linear", G + "circuit_eddy_current_3d.md#validation", request="circuit"),
    Row("em", "Rotating machine with a prescribed angle", "회전각을 지정한 회전기", ("rotating_machine",),
        ("em.rotating_machine2d", "em.rotating_machine_static2d"), "2D", "steady, transient", "linear",
        G + "rotating_machine.md#validation"),
    Row("em", "Rotating machine with an electric circuit", "전기 회로와 결합한 회전기", ("circuit_rotating_machine",), (),
        "2D", "transient", "linear", G + "circuit_rotating_machine.md#validation", request="circuit"),
    Row("em", "Induction heating", "유도 가열", ("induction_heating",),
        ("em.induction_heating_axisymmetric",),
        "axisymmetric", "frequency, steady", "linear", G + "induction_heating.md#validation"),
    Row("em", "Induction heating", "유도 가열", ("induction_heating3d",), ("em.induction_heating3d",),
        "3D", "frequency, steady", "linear; nonlinear k(T)", G + "induction_heating_3d.md#validation"),
    Row("em", "Driven 3D fields with ports and far field", "포트와 원거리장이 있는 3D 구동장",
        ("maxwell3d", "radiation3d"), ("em.driven3d",), "3D", "frequency", "linear", G + "maxwell3d.md#validation"),
    Row("em", "Cavity eigenmodes, vacuum or lossy", "공동 고유모드(진공 또는 손실)", ("cavity", "material_cavity"),
        ("em.cavity3d",), "3D", "modal", "linear", G + "cavity3d_validation.md"),
    Row("em", "TM0 ports on bodies of revolution", "회전체의 TM0 포트", ("axisymmetric_tm0",), ("em.tm0_axisymmetric",),
        "axisymmetric", "frequency", "linear", G + "axisymmetric_tm0.md#validation"),
    # Structures
    Row("structures", "Linear elasticity", "선형 탄성", ("elasticity",), ("mechanics.elasticity2d",),
        "2D", "steady", "linear", G + "elasticity2d_independent_validation.md"),
    Row("structures", "Adaptive mesh refinement for linear elasticity", "선형 탄성 적응 격자 세분",
        ("adaptive_elasticity",), (), "2D", "steady", "linear", G + "adaptive_elasticity.md#validation"),
    Row("structures", "Adaptive mesh refinement for linear elasticity", "선형 탄성 적응 격자 세분",
        ("adaptive_elasticity3d",), (), "3D", "steady", "linear", G + "adaptive_elasticity3d.md#validation"),
    Row("structures", "Steady heat then thermal stress", "정상 열 후 열응력", ("thermal_mechanical", "thermoelasticity"),
        ("mechanics.thermoelastic2d",), "2D", "steady", "linear", G + "thermal_mechanical_independent_validation.md"),
    Row("structures", "Transient heat then quasistatic stress", "과도 열 후 준정적 응력", ("transient_thermal_mechanical",),
        (), "2D", "transient", "linear", G + "transient_thermal_mechanical.md#independent-validation-and-reproduction"),
    Row("structures", "Linear elasticity, isotropic or orthotropic", "선형 탄성, 등방·직교 이방", ("elasticity3d",),
        ("mechanics.elasticity3d",),
        "3D", "steady", "linear", S + "mechanics_elasticity3d.md#validation"),
    Row("structures", "Steady heat, linear elasticity, thermal stress and natural frequencies on hexahedra", "육면체 메시의 정상 열전도, 선형 탄성, 열응력, 고유진동수", ("hexahedra",), (),
        "3D", "steady, modal", "linear", G + "hexahedra.md#validation",
        keys_of=("mechanics.elasticity3d", "mechanics.modes3d", "mechanics.thermoelastic3d"),
        studio_keys=("mechanics.elasticity3d", "mechanics.modes3d")),
    Row("structures", "Steady heat then thermal stress, isotropic or orthotropic", "정상 열 후 열응력, 등방·직교 이방",
        ("thermoelasticity3d",), ("mechanics.thermoelastic3d",), "3D", "steady", "linear", S + "mechanics_thermoelastic3d.md#validation"),
    Row("structures", "Fully anisotropic solids with thermal expansion", "일반 이방 고체와 열팽창",
        ("anisotropic_material",), (), "3D", "steady", "linear", G + "anisotropic_elasticity3d.md#validation"),
    Row("structures", "Moisture diffusion and hygroscopic swelling stress", "수분 확산과 흡습 팽윤 응력", ("moisture3d",),
        ("moisture.transient3d", "mechanics.hygrothermal3d"), "3D", "steady, transient", "linear",
        S + "moisture3d.md#validation"),
    Row("structures", "Transient heat then quasistatic stress", "과도 열 후 준정적 응력", ("transient_thermoelasticity3d",),
        ("mechanics.transient_thermoelastic3d",), "3D", "transient", "linear",
        S + "mechanics_transient_thermoelastic3d.md#validation"),
    Row("structures", "Natural frequencies and mode shapes", "고유진동수와 모드 형상", ("structural_modes3d",),
        ("mechanics.modes3d",), "3D", "modal", "linear", S + "mechanics_modes3d.md#validation"),
    Row("structures", "Natural frequencies under static load", "정적 하중을 받는 고유진동수", ("prestressed_modes3d",),
        ("mechanics.prestressed_modes3d",), "3D", "modal", "linear",
        S + "mechanics_prestressed_modes3d.md#validation"),
    Row("structures", "Harmonic response under static load", "정적 하중을 받는 조화 응답", ("prestressed_harmonic3d",),
        ("mechanics.prestressed_harmonic3d",), "3D", "harmonic", "linear",
        S + "mechanics_prestressed_harmonic3d.md#validation"),
    Row("structures", "Spinning solids: modes, Campbell diagram, critical speeds", "회전하는 고체: 모드, 캠벨 선도, 임계 속도",
        ("rotating_modes3d",), ("mechanics.rotating_modes3d",), "3D", "modal", "linear",
        S + "mechanics_rotating_modes3d.md#validation"),
    Row("structures", "Cyclic symmetry: a wheel from one sector", "순환 대칭: 한 조각으로 푸는 바퀴", ("cyclic_symmetry3d",),
        ("mechanics.cyclic_elasticity3d", "mechanics.cyclic_modes3d"), "3D", "steady, static, modal", "linear", G + "cyclic_symmetry3d.md#validation"),
    Row("structures", "Submodelling: a fine piece of a coarse model", "부분 모델: 거친 모델의 한 부분을 곱게 풀기", ("submodel3d",), (),
        "3D", "steady, static", "linear", G + "submodel3d.md#validation"),
    Row("structures", "Forced harmonic vibration", "강제 조화 진동", ("structural_harmonic3d",), ("mechanics.harmonic3d",),
        "3D", "frequency", "linear", S + "mechanics_harmonic3d.md#validation"),
    Row("structures", "Transient structural dynamics", "과도 구조 동역학", ("structural_transient3d",),
        ("mechanics.transient3d",), "3D", "transient", "linear", S + "mechanics_transient3d.md#validation"),
    Row("structures", "Response spectrum analysis", "응답 스펙트럼 해석", ("response_spectrum3d",),
        ("mechanics.response_spectrum3d",), "3D", "modal", "linear", S + "mechanics_response_spectrum3d.md#validation"),
    Row("structures", "Assembly modes from reduced parts (Craig–Bampton)", "축소한 부품을 결합한 모드(Craig–Bampton)",
        ("substructuring3d",), (), "3D", "modal", "linear", G + "substructuring3d.md#validation"),
    Row("structures", "Bolt preload, rigid and distributing links, point springs and masses",
        "볼트 예하중, 강체 연결과 하중 분배, 점 스프링과 점질량",
        ("structural_connections3d",), (), "3D", "steady, modal", "linear", S + "mechanics_connections3d.md#validation",
        request="connections"),
    Row("structures", "Random base vibration", "랜덤 기초 진동", ("random_vibration3d",),
        ("mechanics.random_vibration3d",), "3D", "frequency", "linear",
        S + "mechanics_random_vibration3d.md#validation"),
    Row("structures", "State-space model of a vibrating part, and joining of parts", "진동하는 부품의 상태 공간 모델과 부품 결합",
        ("structural_state_space3d",), ("mechanics.state_space3d",), "3D", "transient, frequency", "linear", S + "state_space3d.md#validation"),
    Row("structures", "Linear buckling", "선형 좌굴", ("buckling3d",), ("mechanics.buckling3d",),
        "3D", "modal", "linear", S + "mechanics_buckling3d.md#validation"),
    Row("structures", "Plasticity", "소성", ("plasticity3d",), ("mechanics.plasticity3d",),
        "3D", "steady (load steps)", "nonlinear", S + "mechanics_plasticity3d.md#validation"),
    Row("structures", "Cyclic plasticity of metals (Chaboche)", "금속의 반복 소성(Chaboche)", ("chaboche_plasticity3d",), (),
        "3D", "steady (load steps)", "nonlinear", G + "chaboche_plasticity3d.md#validation",
        request="materials.*.back_stresses"),
    Row("structures", "Soil, rock and concrete plasticity (Drucker–Prager)", "흙·암석·콘크리트 소성(Drucker–Prager)",
        ("drucker_prager3d",), (), "3D", "steady (load steps)", "nonlinear", G + "drucker_prager3d.md#validation",
        request="materials.*.cohesion"),
    Row("structures", "Finite-strain plasticity (J2)", "유한 변형 소성(J2)", ("finite_strain_plasticity3d",),
        ("mechanics.finite_strain_plasticity3d",), "3D", "steady (load steps)", "nonlinear",
        S + "mechanics_finite_plasticity3d.md#validation"),
    Row("structures", "Hyperelasticity, large deformation", "초탄성, 대변형", ("hyperelasticity3d",),
        ("mechanics.hyperelasticity3d",), "3D", "steady (load steps)", "nonlinear",
        S + "mechanics_hyperelasticity3d.md#validation"),
    Row("structures", "Contact, frictionless or with friction", "접촉(마찰 없음 또는 마찰)", ("contact3d", "matched_contact3d"), ("mechanics.contact3d",),
        "3D", "steady (load steps)", "nonlinear", S + "mechanics_contact3d.md#validation"),
    Row("structures", "Contact, frictionless or with friction, large sliding",
        "접촉(마찰 없음 또는 마찰, 큰 미끄러짐)", ("contact2d",), ("mechanics.contact2d",),
        "2D", "steady (load steps)", "nonlinear", G + "contact2d.md#validation"),
    Row("structures", "Creep and viscoplasticity (private API)", "크리프와 점소성(비공개 API)",
        ("_creep", "_creep3d", "_anand"), (), "3D", "transient", "nonlinear", G + "creep.md#validation"),
    Row("structures", "Linear viscoelasticity (private API)", "선형 점탄성(비공개 API)", ("_viscoelastic3d",), (),
        "3D", "transient", "linear", G + "viscoelastic.md#validation"),
    Row("structures", "Cohesive-zone delamination", "응집 영역 박리", ("cohesive_zone2d",), ("mechanics.cohesive2d",),
        "2D", "steady (load steps)", "nonlinear", S + "mechanics_cohesive2d.md#validation"),
    Row("structures", "Phase-field brittle fracture (crack path not given)", "상장 취성 파괴(균열 경로 미지정)",
        ("phase_field_fracture2d",), ("mechanics.phase_field_fracture2d",), "2D", "steady (load steps)", "nonlinear",
        G + "phase_field_fracture2d.md#validation"),
    Row("structures", "Phase-field brittle fracture of 3D bodies (crack path not given)",
        "3D 물체의 상장 취성 파괴(균열 경로 미지정)", ("phase_field_fracture3d",),
        ("mechanics.phase_field_fracture3d",), "3D", "steady (load steps)", "nonlinear",
        S + "mechanics_phase_field_fracture3d.md#validation"),
    Row("structures", "Phase-field brittle-ductile fracture with J2 plasticity, plane strain",
        "J2 소성과 결합한 상장 취성–연성 파괴(평면 변형)", ("phase_field_ductile2d",), (), "2D",
        "steady (load steps)", "nonlinear", G + "phase_field_ductile2d.md#validation"),
    Row("structures", "Cohesive-zone delamination", "응집 영역 박리", ("cohesive_zone3d",), ("mechanics.cohesive3d",),
        "3D", "steady (load steps)", "nonlinear", S + "mechanics_cohesive3d.md#validation"),
    Row("structures", "Crack-tip J-integral and stress intensity", "균열 선단 J 적분과 응력 확대 계수", ("fracture",), (),
        "2D", "steady", "linear", G + "fracture2d.md#validation", request="edge_crack"),
    Row("structures", "J-integral and stress intensity along a 3D crack front", "3D 균열 앞면의 J 적분과 응력 확대 계수",
        ("fracture3d",), ("mechanics.crack3d",), "3D", "steady", "linear", S + "mechanics_crack3d.md#validation"),
    Row("structures", "Fatigue crack growth life", "피로 균열 진전 수명", ("crack_growth",), (),
        "post-processing", "—", "—", S + "crack_life.md#validation", request="results.crack_growth"),
    Row("structures", "Fatigue life from a load history", "하중 이력의 피로 수명", ("fatigue",), (),
        "post-processing", "—", "—", S + "fatigue_life.md#validation", request="results.fatigue"),
    Row("structures", "Plates and shells", "판과 쉘", ("mindlin_plate", "laminated_plate", "shell"),
        ("mechanics.plate2d", "mechanics.shell3d"), "2D plate, 3D shell", "steady", "linear",
        S + "mechanics_shell.md#validation"),
    Row("structures", "Failure of composite laminates: ply stresses, criteria, ply discount",
        "복합재 적층판의 파손: 층 응력, 파손 기준, 층 강성 저감", ("laminate_failure",), (),
        "laminate section, 3D shell", "steady", "nonlinear (ply discount)", G + "laminate_failure.md#validation",
         request="failure"),
    Row("structures", "Natural frequencies of plates and shells", "판과 쉘의 고유진동수", ("plate_shell_modes",),
        ("mechanics.plate_modes2d", "mechanics.shell_modes3d"), "2D plate, 3D shell", "modal", "linear",
        S + "mechanics_shell_modes.md#validation"),
    Row("structures", "Linear buckling of plates and shells", "판과 쉘의 선형 좌굴", ("plate_shell_buckling",),
        ("mechanics.plate_buckling2d", "mechanics.shell_buckling3d"), "2D plate, 3D shell", "modal", "linear",
        S + "mechanics_shell_modes.md#validation"),
    Row("structures", "Shells with large deflection, through buckling", "큰 처짐의 쉘, 좌굴을 지나서", ("shell_path",),
        ("mechanics.shell_large_displacement3d",), "3D shell", "steady", "nonlinear (geometry)",
        G + "shell_path.md#validation"),
    Row("structures", "Damage of composite laminates with a fracture energy per mode (crack band)",
        "모드마다 파괴 에너지를 쓰는 복합재 적층판의 손상(균열 띠)", ("laminate_crack_band",),
        ("mechanics.laminate_damage2d",), "3D shell, 2D laminate", "steady",
        "nonlinear (damage)", G + "laminate_crack_band.md#validation"),
    Row("structures", "Frames and trusses: forces, modes and buckling", "골조와 트러스: 부재력, 모드, 좌굴", ("frame3d",),
        ("mechanics.frame3d", "mechanics.frame_modes3d", "mechanics.frame_buckling3d"),
        "3D beams", "steady, modal", "linear", S + "frame3d.md#validation"),
    Row("structures", "Frames and trusses: large displacements, limit points and bifurcations",
        "골조와 트러스: 큰 변위, 한계점, 분기점", ("_frame3d_nonlinear",), ("mechanics.frame_large_displacement3d",),
        "3D beams", "steady", "nonlinear (geometric)", S + "frame_large_displacement3d.md#validation"),
    Row("structures", "Topology optimization (minimum compliance)", "위상 최적화(최소 컴플라이언스)",
        ("topology_optimization",), ("mechanics.topology2d",), "2D", "steady", "linear state",
        S + "mechanics_topology2d.md#validation"),
    Row("structures", "Topology optimization (minimum compliance)", "위상 최적화(최소 컴플라이언스)",
        ("topology_optimization3d",), ("mechanics.topology3d",), "3D", "steady", "linear state",
        S + "mechanics_topology3d.md#validation"),
    Row("structures", "Explicit dynamics, finite strain", "양해법 동역학(유한 변형률)", ("explicit_dynamics3d",),
        ("mechanics.explicit_dynamics3d",), "3D", "transient", "nonlinear", G + "explicit_dynamics3d.md#validation"),
    Row("structures", "Poroelasticity (Biot), quasistatic", "준정적 다공탄성(Biot)", ("poroelasticity",), ("mechanics.poroelasticity2d",),
        "2D", "transient", "linear", S + "porous2d.md#validation"),
    Row("structures", "Shape derivatives", "형상 미분", ("shape",), (),
        "2D, 3D", "steady", "linear", G + "shape_derivative.md#validation"),
    # Acoustics
    Row("acoustics", "Acoustic pressure and modes", "음압과 음향 모드", ("acoustics3d",),
        ("acoustics.pressure3d", "acoustics.modes3d"), "3D", "frequency, modal", "linear",
        S + "acoustics3d.md#validation"),
    Row("acoustics", "Exterior radiation and scattering (boundary elements)", "외부 방사와 산란(경계요소)",
        ("acoustics3d_boundary",), (), "3D", "frequency", "linear", G + "acoustics3d_boundary.md#validation"),
    Row("acoustics", "Thermoviscous acoustics (viscous and thermal wall losses)", "열점성 음향(벽의 점성·열 손실)",
        ("thermoviscous_acoustics",), ("acoustics.thermoviscous2d",), "2D, axisymmetric", "frequency", "linear",
        G + "thermoviscous_acoustics.md#validation"),
    Row("acoustics", "Porous sound absorbers (equivalent fluids; also a moving frame, Biot)", "다공성 흡음재(등가 유체, 움직이는 골격(Biot)도)", ("porous_acoustics",), (),
        "2D, axisymmetric, 3D", "frequency", "linear", G + "porous_acoustics.md#validation",
        keys_of=("acoustics.pressure3d", "acoustics.thermoviscous2d"), studio_keys=("acoustics.thermoviscous2d",)),
    Row("acoustics", "Perforated and microperforated plates", "타공판과 미세 타공판", ("perforated_plates",), (),
        "2D, axisymmetric, 3D", "frequency", "linear", G + "perforated_plates.md#validation",
        keys_of=("acoustics.pressure3d", "acoustics.thermoviscous2d"), studio_keys=("acoustics.thermoviscous2d",)),
    Row("acoustics", "Silencers and duct parts: ports with duct modes, scattering matrix, transmission loss", "소음기와 덕트 부품: 덕트 모드 포트, 산란 행렬, 투과 손실", ("acoustic_ports",), (),
        "3D", "frequency", "linear", G + "acoustic_ports.md#validation"),
    Row("acoustics", "Layered absorbers and walls: angles, diffuse field, finite sample (closed forms)", "층상 흡음재와 벽: 각도, 확산 음장, 유한한 시편(닫힌 식)", ("layered_acoustics",), (),
        "layers; strip or rectangle", "frequency", "linear", G + "layered_acoustics.md#validation"),
    Row("acoustics", "Vibroacoustics (structure and air)", "진동음향(구조와 공기)", ("vibroacoustics3d",),
        ("mechanics.vibroacoustic3d",), "3D", "frequency", "linear", S + "mechanics_vibroacoustic3d.md#validation"),
    Row("acoustics", "Solid vibrating in an unbounded fluid", "무한 유체 속 고체의 진동", ("vibroacoustics3d_exterior",),
        ("mechanics.vibroacoustic_exterior3d",), "3D", "frequency", "linear", S + "mechanics_vibroacoustic_exterior3d.md#validation"),
    # Piezoelectricity
    Row("piezo", "Piezoelectricity", "압전", ("piezoelectric",), (),
        "2D", "steady", "linear", G + "piezoelectric.md#validation"),
    Row("piezo", "Piezoelectricity", "압전", ("piezoelectric3d",),
        ("piezoelectric.static3d", "piezoelectric.modes3d", "piezoelectric.harmonic3d"), "3D",
        "steady, modal, frequency", "linear", G + "piezoelectric3d.md#validation"),
    # Fluids
    Row("fluids", "Stokes and Navier-Stokes flow", "Stokes와 Navier-Stokes 유동", ("stokes", "navier_stokes"),
        ("flow.stokes2d", "flow.navier_stokes2d"), "2D", "steady", "linear (Stokes); nonlinear (Navier-Stokes)",
        S + "flow2d.md#validation-2026-12-15"),
    Row("fluids", "Stokes and Navier-Stokes flow", "Stokes와 Navier-Stokes 유동", ("stokes3d", "navier_stokes3d"),
        ("flow.stokes3d", "flow.navier_stokes3d"), "3D", "steady", "linear (Stokes); nonlinear (Navier-Stokes)",
        S + "flow3d.md#verification-2026-12-16"),
    Row("fluids", "Transient Navier-Stokes flow", "과도 Navier-Stokes 유동", ("transient_navier_stokes",),
        ("flow.transient_navier_stokes2d",), "2D", "transient", "nonlinear",
        S + "transient_flow.md#validation"),
    Row("fluids", "Transient Navier-Stokes flow", "과도 Navier-Stokes 유동", ("transient_navier_stokes3d",),
        ("flow.transient_navier_stokes3d",), "3D", "transient", "nonlinear",
        S + "transient_flow.md#validation"),
    Row("fluids", "Liquid-metal duct flow in a magnetic field", "자기장 속 액체금속의 관로 유동", ("mhd_duct",),
        ("flow.mhd_duct2d",),
        "2D", "steady", "linear", G + "mhd_duct.md#validation"),
    Row("fluids", "Temperature in a liquid-metal duct, with buoyancy in a vertical one",
        "액체금속 관로의 온도, 수직 관로에서는 부력도", ("duct_heat", "duct_buoyancy"), ("thermal.mhd_duct2d",),
        "2D", "steady", "linear", S + "mhd_duct_heat2d.md#validation"),
    Row("fluids", "Liquid-metal flow in a magnetic field", "자기장 속 액체금속 유동", ("mhd",), ("flow.mhd2d",),
        "2D", "steady", "nonlinear", G + "mhd.md#validation"),
    Row("fluids", "Liquid-metal flow in a magnetic field", "자기장 속 액체금속 유동", ("mhd3d",), ("flow.mhd3d",),
        "3D", "steady", "nonlinear", G + "mhd.md#validation"),
    Row("fluids", "Non-Newtonian flow", "비뉴턴 유동", ("non_newtonian",), (),
        "2D", "steady", "nonlinear", G + "non_newtonian.md#validation"),
    Row("fluids", "Viscoelastic flow (Oldroyd-B, Giesekus)", "점탄성 유동(Oldroyd-B, Giesekus)", ("viscoelastic_flow2d",),
        (), "2D", "steady", "nonlinear", G + "viscoelastic_flow2d.md#validation"),
    Row("fluids", "Turbulence (RANS, Spalart-Allmaras) (experimental)", "난류(RANS, Spalart-Allmaras)(실험적)",
        ("rans",), (),
        "2D", "steady", "nonlinear", G + "rans.md#validation"),
    Row("fluids", "Turbulence (RANS, k-omega SST) (experimental)", "난류(RANS, k-ω SST)(실험적)",
        ("rans_sst",), (),
        "2D", "steady", "nonlinear", G + "rans_sst.md#validation"),
    Row("fluids", "Two-phase flow with surface tension (level set)", "표면장력이 있는 2상 유동(레벨셋)", ("level_set",), (),
        "2D", "transient", "nonlinear", G + "level_set.md#validation"),
    Row("fluids", "Darcy flow in porous media", "다공성 매질의 Darcy 유동", ("porous_flow",),
        ("flow.darcy2d", "flow.darcy_transient2d"), "2D", "steady, transient", "linear", S + "porous2d.md#validation"),
    Row("fluids", "Variably saturated flow in soils (Richards equation)", "토양의 변포화 유동(Richards 방정식)",
        ("richards",), ("flow.richards2d",), "2D", "steady, transient", "nonlinear", G + "richards.md#validation"),
    Row("fluids", "Solutes in variably saturated soils: advection, dispersion, sorption, decay",
        "변포화 토양의 용질: 이류, 분산, 흡착, 붕괴", ("richards_solute",), (), "2D", "transient", "linear",
        G + "richards_solute.md#validation", request="solute"),
    Row("fluids", "Variably saturated flow in soils (Richards equation)", "토양의 변포화 유동(Richards 방정식)",
        ("richards3d",), (), "3D", "steady, transient", "nonlinear", G + "richards3d.md#validation"),
    Row("fluids", "Thin-film flow (Reynolds): bearings, gas films, squeeze films", "얇은 막 유동(Reynolds): 베어링, 기체 막, 압착막",
        ("thin_film",), ("flow.thin_film2d",), "2D", "steady, transient, frequency", "linear; nonlinear", G + "thin_film.md#validation"),
    Row("fluids", "Elastohydrodynamic lubrication: line contacts, also with heat, and point contacts", "탄성유체윤활: 선접촉(열 포함)과 점접촉",
        ("elastohydrodynamic",), ("mechanics.elastohydrodynamic_contact",), "2D, 3D", "steady", "nonlinear", G + "elastohydrodynamic.md#validation"),
    Row("fluids", "Fluid-structure interaction", "유체-구조 연성", ("fsi",), ("fsi.steady2d", "fsi.transient2d"),
        "2D", "steady, transient", "nonlinear", G + "fsi.md#validation"),
    Row("fluids", "Fluid-structure interaction", "유체-구조 연성", ("fsi3d",), (),
        "3D", "steady", "nonlinear", G + "fsi3d.md#validation"),
    Row("fluids", "Fluid-structure interaction", "유체-구조 연성", ("fsi3d_transient",), (),
        "3D", "transient", "nonlinear", G + "fsi3d_transient.md#validation"),
    Row("fluids", "Compressible flow (Euler; laminar Navier–Stokes in Python)", "압축성 유동(Euler, 파이썬에서는 층류 Navier–Stokes도)",
        ("compressible_flow",), ("flow.compressible2d",), "2D, axisymmetric", "transient", "nonlinear",
        G + "compressible_flow.md#validation"),
    Row("fluids", "Natural convection (Boussinesq, laminar)", "자연 대류(Boussinesq, 층류)", ("buoyant_flow",),
        ("thermal.buoyant2d",), "2D", "steady", "nonlinear", S + "buoyant_flow.md#validation"),
    Row("fluids", "Natural convection (Boussinesq, laminar)", "자연 대류(Boussinesq, 층류)", ("transient_buoyant_flow",),
        ("thermal.transient_buoyant2d",), "2D", "transient", "nonlinear", S + "transient_buoyant_flow.md#validation"),
    Row("fluids", "Natural convection of a gas (low Mach, variable density, laminar)",
        "기체 자연 대류(저마하, 가변 밀도, 층류)", ("low_mach_buoyant_flow",), ("thermal.low_mach_buoyant2d",), "2D", "steady", "nonlinear",
        S + "low_mach_buoyant_flow.md#validation"),
    Row("fluids", "Natural convection (Boussinesq, laminar)", "자연 대류(Boussinesq, 층류)", ("buoyant_flow3d",),
        ("thermal.buoyant3d",), "3D", "steady", "nonlinear", S + "buoyant_flow3d.md#validation"),
    # Chemistry: species transport and electrochemistry
    Row("chemistry", "Transport of diluted species with reactions", "반응이 있는 희석 화학종의 수송",
        ("species_transport",), ("species.transport2d",), "2D", "steady, transient", "nonlinear",
        G + "species_transport.md#validation"),
    Row("chemistry", "Transport of diluted species with reactions", "반응이 있는 희석 화학종의 수송",
        ("species_transport3d",), (), "3D", "steady, transient", "nonlinear",
        G + "species_transport3d.md#validation"),
    Row("chemistry", "Current distribution (dilute transport, Butler-Volmer)", "전류 분포(묽은 용액 수송, Butler-Volmer)",
        ("electrochemistry",), ("electrochemistry.secondary2d", "electrochemistry.tertiary2d"), "2D",
        "steady, transient", "nonlinear", G + "electrochemistry.md#validation"),
    Row("chemistry", "Lithium-ion cell, porous electrodes (P2D, constant-current discharge)",
        "리튬 이온 전지, 다공성 전극(P2D, 정전류 방전)", ("lithium_ion",), (), "1D", "transient", "nonlinear",
        G + "lithium_ion.md#validation"),
    # General
    Row("general", "User-defined PDEs as weak forms", "약형식으로 정의한 사용자 PDE", ("weak_form",), (),
        "2D, 3D", "steady", "linear", G + "weak_form.md#validation"),
)

# Public galerkin modules that implement no physics of their own, with the reason.
INFRASTRUCTURE = {
    "assembly": "2D matrix assembly", "assembly3d": "3D matrix assembly",
    "curved_mesh3d": "second-order 3D meshes with curved edges",
    "dense_residual": "dense residual helpers", "edge": "2D edge elements", "edge3d": "3D edge elements",
    "factorizations": "linear-solver back ends", "gmsh": "Gmsh mesh reading", "heat_source": "heat-source helpers",
    "interop": "export to other formats", "kernels": "element kernels", "materials": "material containers",
    "mesh": "2D meshes", "mesh3d": "3D meshes", "mode_coordinates": "mode post-processing",
    "mode_overlap": "mode post-processing", "pml": "perfectly matched layers", "postprocess": "post-processing",
    "property_laws": "temperature laws of material properties (used by buoyant_flow)",
    "quadratic_mesh3d": "second-order 3D meshes", "round_surfaces": "volume that a mesh file's flat faces cut off a round shape",
    "section_convergence3d": "3D convergence helpers", "slender_solid3d": "mesh check before a solve",
    "plastic_locking": "locking check of linear cells after a plastic solve",
    "plastic_steps": "load-step check after a plastic solve",
    "large_deflection": "large-deformation check of a linear solution", "solver": "linear solvers", "state_space_export": "state-space models as files and FMI units",
    "stress_recovery": "stiffness check of linear cells after a mechanics solve",
}
INFRASTRUCTURE_PREFIXES = {"laplace_": "panel-electrostatics internals (see panel_electrostatics)"}

HEADERS = {
    "en": ("Physics", "Dimension", "Time", "Linearity", "Python engine", "JSON document", "Studio", "Validation"),
    "ko": ("물리", "차원", "시간", "선형성", "Python 엔진", "JSON 문서", "Studio", "검증"),
}
WORDS = {
    "ko": {"yes": "예", "no": "아니요", "partly": "일부", "Python only": "Python만", "page": "문서",
           "steady": "정상", "transient": "과도", "modal": "모드", "frequency": "주파수",
           "steady (load steps)": "정상(하중 단계)", "post-processing": "후처리", "axisymmetric": "축대칭",
           "2D plate, 3D shell": "2D 판, 3D 쉘", "3D beams": "3D 보", "linear": "선형", "nonlinear": "비선형",
           "linear state": "선형 상태", "private": "비공개"},
}


def registered_types() -> dict[str, str]:
    """Every registered document type and the name of the kind that owns it."""
    from simcase import registry

    return {t: kind.name for kind in registry.kinds() for t in kind.types}


def studio_types() -> set[str]:
    """The document types some Studio route runs, read from the constants it dispatches on."""
    found: set[str] = set()
    for module, attribute, how in STUDIO_SOURCES:
        value = getattr(importlib.import_module(module), attribute)
        if how == "one":
            found.add(value)
        else:
            found.update(value.keys() if how == "keys" else value)
    return found


def public_modules() -> set[str]:
    return {p.stem for p in GALERKIN.glob("*.py") if not p.name.startswith("_")}


def requests() -> set[str]:
    """The keys of a simcase document that ask for more: the shared ones by their slot patterns, and those of a physics
    entry as they stand in it (``connections`` for ``physics.*{type}.connections``)."""
    slots = importlib.import_module("simcase.slots")
    entries = {slot["pattern"].split("}.", 1)[-1] for kind in importlib.import_module("simcase.registry").kinds()
               for slot in kind.slots if slot["pattern"].startswith("physics.*{") and slot["kind"] != "refused"}
    return {slot["pattern"] for slot in slots.shared_slots()} | entries


def studio_cell(row: Row, studio: set[str]) -> str:
    named = row.documents + row.keys_of
    hit = [t for t in row.documents if t in studio] + [t for t in row.studio_keys if t in studio]
    return "no" if not hit else "yes" if len(hit) == len(named) else "partly"


SOURCE = Path(__file__).resolve()
HERE = "tools/capability_table.py"


def source_lines() -> dict[str, object]:
    """Line numbers in this file: each Row( in ROWS in order, the end of ROWS, and INFRASTRUCTURE."""
    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    begin = next(n for n, line in enumerate(lines, 1) if line.startswith("ROWS:"))
    end = next(n for n, line in enumerate(lines, 1) if n > begin and line == ")")
    rows = [n for n, line in enumerate(lines, 1) if begin < n < end and line.lstrip().startswith("Row(")]
    infrastructure = next(n for n, line in enumerate(lines, 1) if line.startswith("INFRASTRUCTURE = {"))
    return {"rows": rows, "end": end, "infrastructure": infrastructure}


def where(index: int, rows, lines) -> str:
    """'tools/capability_table.py:<line>: row "<name>" (<dimension>)' for a row of ROWS."""
    row = rows[index]
    line = lines["rows"][index] if len(rows) == len(lines["rows"]) else None
    return f"{HERE}:{line}: " * (line is not None) + f"row \"{row.en}\" ({row.dimension})"


def check(rows=ROWS) -> list[str]:
    """Every disagreement between ROWS and the code or the docs, as messages that name the type or
    module and the line of this file to change."""
    problems: list[str] = []
    lines = source_lines()
    new_row = f"add a Row(...) naming it to ROWS ({HERE}:{lines['end']} closes ROWS; keep rows of one area together)"
    add_row = f"{new_row} or add it to the documents of the row whose engine solves it"
    add_module = f"{new_row} or add it to the engine of the row whose physics it solves"
    types = registered_types()
    seen: dict[str, int] = {}
    for index, row in enumerate(rows):
        if row.area not in AREAS:
            problems.append(f"{where(index, rows, lines)}: unknown area {row.area!r}; use one of {', '.join(AREAS)}")
        if row.request and row.request not in requests():
            problems.append(f"{where(index, rows, lines)} names the document key {row.request}, which simcase's slot "
                            "table does not hold; correct or remove it")
        for t in row.keys_of:
            if t not in types or t in row.documents:
                problems.append(f"{where(index, rows, lines)}: keys_of names {t}, which must be a registered document type of another row")
        for t in set(row.studio_keys) - set(row.keys_of):
            problems.append(f"{where(index, rows, lines)}: studio_keys names {t}, which is not in the row's keys_of")
        for t in row.documents:
            if t not in types:
                problems.append(f"{where(index, rows, lines)} names document type {t}, which simcase.registry "
                                "does not register; correct or remove it")
            if t in seen:
                problems.append(f"{where(index, rows, lines)} names document type {t}, which "
                                f"{where(seen[t], rows, lines)} also names; keep it in one row")
            seen[t] = index
    for t in sorted(set(types) - set(seen)):
        problems.append(f"document type {t} (simcase kind {types[t]}) is registered but in no row: {add_row}")

    studio = studio_types()
    sources = next(n for n, line in enumerate(SOURCE.read_text(encoding="utf-8").splitlines(), 1)
                   if line.startswith("STUDIO_SOURCES"))
    for module in sorted(STUDIO_DIR.rglob("*.py")):
        named_types = set(re.findall(r"[\"']([a-z0-9_]+\.[a-z0-9_]+)[\"']", module.read_text(encoding="utf-8")))
        for t in sorted((named_types & set(types)) - studio - set(STUDIO_NAMED_NOT_RUN)):
            problems.append(f"{module.relative_to(ROOT).as_posix()} names document type {t}, which no run table in "
                            f"STUDIO_SOURCES ({HERE}:{sources}) holds: add the run table of the route that runs it, "
                            "or list it in STUDIO_NAMED_NOT_RUN with the reason Studio names it")
    for t in sorted(set(STUDIO_NAMED_NOT_RUN) & studio):
        problems.append(f"STUDIO_NAMED_NOT_RUN lists {t}, but a Studio run table holds it; remove it from the list")

    named: dict[str, int] = {}
    for index, row in enumerate(rows):
        for module in row.engine:
            if not (GALERKIN / f"{module}.py").is_file():
                problems.append(f"{where(index, rows, lines)} names galerkin.{module}, but "
                                f"packages/galerkin/src/galerkin/{module}.py does not exist")
            if module in named:
                problems.append(f"{where(index, rows, lines)} names galerkin.{module}, which "
                                f"{where(named[module], rows, lines)} also names; keep it in one row")
            named[module] = index
    for module in sorted(public_modules()):
        infrastructure = module in INFRASTRUCTURE or any(module.startswith(p) for p in INFRASTRUCTURE_PREFIXES)
        if module in named and infrastructure:
            problems.append(f"{where(named[module], rows, lines)} names galerkin.{module}, which INFRASTRUCTURE "
                            f"({HERE}:{lines['infrastructure']}) also lists; keep one")
        elif module not in named and not infrastructure:
            problems.append(f"public module galerkin.{module} (packages/galerkin/src/galerkin/{module}.py) is in "
                            f"no row: {add_module}, or list it in INFRASTRUCTURE "
                            f"({HERE}:{lines['infrastructure']}) with a reason if it solves no physics itself")
    for module in sorted(set(INFRASTRUCTURE) - public_modules()):
        problems.append(f"INFRASTRUCTURE ({HERE}:{lines['infrastructure']}) lists galerkin.{module}, but "
                        f"packages/galerkin/src/galerkin/{module}.py does not exist")

    cache: dict[Path, set[str]] = {}
    for index, row in enumerate(rows):
        path, _, anchor = row.validation.partition("#")
        page = ROOT / path
        if not page.is_file():
            problems.append(f"{where(index, rows, lines)}: validation page {path} does not exist")
        elif anchor and anchor not in anchors(page, cache):
            problems.append(f"{where(index, rows, lines)}: {path} has no heading #{anchor}")
    return problems


def translate(text: str, language: str) -> str:
    words = WORDS.get(language, {})
    if text in words:
        return words[text]
    return ", ".join(words.get(part, part) for part in text.split(", "))


def render(language: str, rows=ROWS) -> str:
    """The Markdown table for one page, with links relative to that page."""
    page_dir = PAGES[language].parent
    studio = studio_types()
    cache: dict[Path, set[str]] = {}
    headers = HEADERS[language]
    lines = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    area = None
    for row in rows:
        if row.area != area:
            area = row.area
            title = AREAS[area][0 if language == "en" else 1]
            lines.append(f"| **{title}** |" + " |" * (len(headers) - 1))
        name = row.en if language == "en" else row.ko
        engine = ", ".join(f"`{m}`" for m in row.engine)
        if any(m.startswith("_") for m in row.engine):
            engine += f" ({translate('private', language)})"
        asked = row.documents + row.keys_of or ((row.request,) if row.request else ())
        documents = ", ".join(f"`{t}`" for t in asked) or translate("Python only", language)
        target = link(row.validation, language, page_dir, cache)
        cells = (name, translate(row.dimension, language), translate(row.time, language),
                 linearity(row.linearity, language), engine, documents,
                 translate(studio_cell(row, studio), language), f"[{translate('page', language)}]({target})")
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def headings(path: Path) -> list[str]:
    """The anchors of a page's headings outside fenced code, in order (first occurrences only)."""
    found, fence = [], False
    for line in path.read_text(encoding="utf-8").splitlines():
        if FENCE.match(line):
            fence = not fence
        elif not fence and (match := HEADING.match(line)):
            found.append(slug(match.group(2)))
    return found


def relative(target: Path, start: Path) -> str:
    """The link from a page's directory to a file, with forward slashes. Windows has no relative path between two
    drives (a page in a temporary directory on C:, the checkout on D:): the link is then the file's full path."""
    try:
        return Path(os.path.relpath(target, start)).as_posix()
    except ValueError:
        return Path(target).as_posix()


def link(validation: str, language: str, page_dir: Path, cache: dict[Path, set[str]]) -> str:
    """The validation link for one page. A translated page is used where it exists; its anchor is
    the heading at the same position when both pages have the same number of headings, and the
    link goes to the top of the translated page otherwise."""
    path, _, anchor = validation.partition("#")
    target = ROOT / path
    if language != "en":
        translated = ROOT / "docs" / "locales" / language / "pages" / Path(path).relative_to("docs")
        if translated.is_file():
            if anchor:
                english, other = headings(target), headings(translated)
                anchor = other[english.index(anchor)] if len(english) == len(other) and anchor in english else ""
                if anchor and anchor not in anchors(translated, cache):
                    anchor = ""
            target = translated
    return relative(target, page_dir) + (f"#{anchor}" if anchor else "")


def shown(path: Path) -> str:
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def linearity(text: str, language: str) -> str:
    if language == "en":
        return text
    out = text
    for en, ko in (("nonlinear", "비선형"), ("linear state", "선형 상태"), ("linear", "선형"),
                   ("by Newton", "(Newton)"), ("radiation", "복사"), ("natural convection", "자연 대류"),
                   ("(static)", "(정자기)")):
        out = out.replace(en, ko)
    return out


def summary(rows=ROWS) -> dict[str, int]:
    studio = studio_types()
    types = registered_types()
    return {
        "rows": len(rows),
        "document types": len(types),
        "rows with a JSON document": sum(1 for r in rows if r.documents or r.keys_of or r.request),
        "rows in Python only": sum(1 for r in rows if not (r.documents or r.keys_of or r.request)),
        "document types Studio runs": len(set(types) & studio),
        "rows Studio runs fully": sum(1 for r in rows if studio_cell(r, studio) == "yes"),
    }


def render_summary(page: Path, language: str, rows=ROWS) -> str:
    """The summary list for a page that links to the capability page of its language."""
    n = summary(rows)
    target = relative(PAGES[language], page.parent)
    areas = [AREAS[a][0 if language == "en" else 1] for a in dict.fromkeys(r.area for r in rows) if a != "general"]
    if language == "en":
        listed = ", ".join(a[0].lower() + a[1:] for a in areas[:-1]) + " and " + areas[-1].lower()
        return "\n".join((
            f"- **{n['rows']} capabilities** in the [capability table]({target}): {listed}, plus "
            "user-defined weak forms.",
            f"- **{n['document types']} JSON document types**, run from Python or the command line, cover "
            f"{n['rows with a JSON document']} of them; the other {n['rows in Python only']} are Python engines only.",
            f"- **Studio** runs {n['document types Studio runs']} of the {n['document types']} document types "
            f"({n['rows Studio runs fully']} capabilities fully), besides the studies of its CAD workspace.",
            "- Every row names its dimension, time behaviour and linearity and links the page with its validation.",
            "- **3D shapes and meshloom.** A 3D document whose component is one stack of flat slab layers (a single "
            "`layers` feature) needs no extra mesher. Every other 3D shape, including a plain box written without "
            f"`layers`, needs [meshloom]({relative(MESHLOOM[language], page.parent)}), which "
            '`pip install "openphysics[cad]"` adds. '
            f"[Examples that need it]({target}#3d-shapes-that-need-meshloom).",
        ))
    listed = ", ".join(areas)
    return "\n".join((
        f"- [기능 표]({target})의 **기능 {n['rows']}개**: {listed}, 그리고 사용자 정의 약형식.",
        f"- Python이나 명령줄에서 실행하는 **JSON 문서 유형 {n['document types']}개**가 그중 "
        f"{n['rows with a JSON document']}개를 다루고, 나머지 {n['rows in Python only']}개는 Python 엔진으로만 씁니다.",
        f"- **Studio**는 문서 유형 {n['document types']}개 중 {n['document types Studio runs']}개를 실행합니다"
        f"(기능 {n['rows Studio runs fully']}개는 전부). CAD 작업 공간의 study는 따로 실행합니다.",
        "- 각 행은 차원, 시간 거동, 선형성을 적고 검증이 실린 문서로 연결합니다.",
        "- **3D 형상과 meshloom.** 구성 요소가 평평한 층 한 벌(`layers` 피처 하나)인 3D 문서에는 추가 메셔가 필요 "
        "없습니다. `layers` 없이 쓴 단순한 상자를 포함해 그 밖의 3D 형상에는 "
        f"[meshloom]({relative(MESHLOOM[language], page.parent)})이 필요하며, "
        '`pip install "openphysics[cad]"`가 함께 설치합니다. '
        f"[meshloom이 필요한 예제]({target}#meshloom이-필요한-3d-형상).",
    ))


def replace_between(text: str, body: str, begin: str = BEGIN, end: str = END) -> str:
    start, stop = text.index(begin), text.index(end)
    return text[: start + len(begin)] + "\n" + body + "\n" + text[stop:]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--print", choices=sorted(PAGES), help="print one table to standard output")
    args = parser.parse_args(argv)
    if args.print:
        print(render(args.print))
        return 0
    problems = check()
    targets = [(page, language, BEGIN, END, render) for language, page in PAGES.items()]
    targets += [(page, language, SUMMARY_BEGIN, SUMMARY_END, lambda lang, page=page: render_summary(page, lang))
                for page, language in SUMMARY_PAGES.items()]
    for page, language, begin, end, make in targets:
        if not page.is_file():
            problems.append(f"{shown(page)} does not exist")
            continue
        text = page.read_text(encoding="utf-8")
        if begin not in text or end not in text:
            problems.append(f"{shown(page)} lacks the {begin} and {end} markers")
            continue
        new = replace_between(text, make(language), begin, end)
        if args.write and not problems:
            page.write_text(new, encoding="utf-8", newline="\n")
        elif args.check and new != text:
            problems.append(f"{shown(page)}: the block between {begin} and {end} is out of date; run "
                            "python tools/capability_table.py --write")
    for problem in problems:
        print(problem)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
