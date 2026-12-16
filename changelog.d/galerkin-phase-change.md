# Added

## English

- `galerkin`: **transient heat with solid–liquid phase change by the enthalpy method.** `galerkin.phase_change.solve_phase_change_heat` advances 2D (and, on a one-cell strip, 1D) P1 heat conduction with latent heat absorbed at a melting temperature or across a mushy range, phase-dependent conductivity and heat capacity, Dirichlet, constant inward flux, convection and source, lumped (default) or consistent mass, and a semismooth Newton solve per backward-Euler step ([contract and validation](docs/packages/galerkin/phase_change.md)). Validated against one- and two-phase Neumann solutions, energy conservation, the zero-latent-heat limit of `solve_transient_heat` and scikit-fem; several registered convergence orders are recorded as not met.
- `physmat`: **the quantities `volumetric_latent_heat`** (J/m^3), **`solidus_temperature` and `liquidus_temperature`** (K), and the outputs `liquid_fraction` (1) and `volumetric_enthalpy` (J/m^3) join the registry.

## 한국어

- `galerkin`: **엔탈피법 고체–액체 상변화 과도 열을 더합니다.** `galerkin.phase_change.solve_phase_change_heat`는 녹는 온도 또는 mushy 구간의 잠열, 상별 열전도도·열용량, Dirichlet·상수 유입 플럭스·대류·열원, 집중(기본) 또는 일치 질량으로 2D(한 칸 띠에서는 1D) P1 열전도를 계산하고, 후퇴 Euler 단계마다 반평활 Newton으로 풉니다([계약과 검증](packages/galerkin/phase_change.md)). 1상·2상 Neumann 해, 에너지 보존, `solve_transient_heat`의 잠열 0 극한, scikit-fem과 비교했고, 등록한 수렴 차수 몇 개는 미충족으로 기록했습니다.
- `physmat`: **양 `volumetric_latent_heat`**(J/m^3), **`solidus_temperature`·`liquidus_temperature`**(K), 출력 `liquid_fraction`(1)·`volumetric_enthalpy`(J/m^3)를 등록부에 더합니다.
