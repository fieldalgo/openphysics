# Added

## English

- `galerkin`: **two-phase flow 2D, stage 2: three options of `solve_two_phase_flow`**, each off by default.
  - **`surface_tension_scheme="semi_implicit"`** adds the implicit part of the interface moved by the new velocity, `dt sigma int delta (grad(u - u*) P) : (grad v P)`. **It delays spurious currents but does not stop them:** on the static bubble at n = 40 over 100 steps the capillary number reaches 0.021 at dt = 0.01, 0.10 at 0.02 and 0.13 at 0.05. On an oscillating drop at 3.1 times the bound the shape does not oscillate as it should. Keep the step below the explicit capillary bound for long runs.
  - **`redistancing="interface_preserving"`** (also on `advect_level_set` and `redistance_level_set`) keeps the values on the cut sub-triangles, so redistancing leaves the contour and the area exactly unchanged.
  - **`newton_jacobian="reused"`** factorizes the Newton Jacobian once per step and iterates corrections with it.
  - **Validation.** Twelve gates were registered before the code. Met:
    - the static-bubble Laplace jump at the step where the explicit scheme is unstable (order 1.91, 10 steps);
    - the reused Jacobian against the exact one (3.2e-9);
    - the rising bubble of Hysing et al. (2009), test case 1, at h = 1/40 with the three options (within 0.15%);
    - test case 2's first rise-velocity maximum (−0.97%, its time within 0.001);
    - Zalesak's disk without area correction (6.2e-4);
    - interface-preserving redistancing (exactly unchanged);
    - the single vortex's area without correction (5.8e-3 at n = 128, against 2.6e-2 in stage 1);
    - injections (i)–(iii) detected; determinism, refusals and rest.
  - **Registered, not met.** The static bubble at about 30 times the capillary bound over 100 steps (capillary number 0.13 against 5e-3). The reused Jacobian's speedup, 1.57× against 2×. Test case 2's final centroid, −2.7% against 1.5%. The capillary oscillation's period: the drop does not oscillate, so no period is measured (only 2 of the 4 zero crossings in two periods). The single vortex's shape order, 1.37 against 1.5 (its 6 h budget was exceeded: 6.9 h).
  - **Not decidable.** Injection (iv), σ × 4 in the oscillation: the uninjected run gives no period either.
  - **Not evaluated.** Test case 1 at h = 1/80 (estimated 19 h, above the 12 h cap).
  - **Reported.** The explicit scheme on the oscillation fails at step 20, at 3.1 times its bound.

  [2D level sets and two-phase flow](docs/packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian).

## 한국어

- `galerkin`: **2상 유동 2D 2단계: `solve_two_phase_flow`의 세 선택지.** 모두 기본값에서는 꺼져 있습니다.
  - **`surface_tension_scheme="semi_implicit"`**는 새 속도로 움직인 경계면의 암시적 부분 `dt sigma int delta (grad(u - u*) P) : (grad v P)`를 더합니다. **기생 흐름을 늦출 뿐 막지 못합니다.** n = 40 정지 기포를 100걸음 돌리면 모세관 수가 dt = 0.01에서 0.021, 0.02에서 0.10, 0.05에서 0.13에 이릅니다. 한계의 3.1배 걸음에서는 진동하는 방울이 제대로 진동하지 않습니다. 긴 실행에서는 걸음을 명시적 모세관 한계보다 작게 두십시오.
  - **`redistancing="interface_preserving"`**(`advect_level_set`, `redistance_level_set`에도 있음)은 잘린 부분 삼각형의 값을 그대로 두어, 재거리화가 등고선과 면적을 정확히 바꾸지 않습니다.
  - **`newton_jacobian="reused"`**는 걸음마다 Newton Jacobian을 한 번 분해하고 그것으로 보정을 반복합니다.
  - **검증.** 코드보다 먼저 기준 12개를 등록했습니다. 충족한 것:
    - 명시적 방식이 불안정한 걸음에서의 정지 기포 Laplace 압력 차(차수 1.91, 10걸음);
    - 재사용 Jacobian과 정확한 Jacobian의 비교(3.2e-9);
    - 세 선택지로 h = 1/40에서 푼 Hysing 외(2009) 상승 기포 시험 1(0.15% 안);
    - 시험 2의 첫 상승 속도 최대(−0.97%, 시각 차 0.001 안);
    - 면적 보정 없는 Zalesak 원판(6.2e-4);
    - 경계면 보존 재거리화(정확히 그대로);
    - 보정 없는 단일 소용돌이의 면적(n = 128에서 5.8e-3, 1단계 2.6e-2);
    - 주입 (i)–(iii) 검출; 결정성, 거부, 정지 유지.
  - **등록, 미충족.** 모세관 한계의 약 30배 걸음으로 100걸음 돌린 정지 기포(모세관 수 0.13, 기준 5e-3). 재사용 Jacobian의 속도 향상 1.57배(기준 2배). 시험 2의 최종 무게중심 −2.7%(기준 1.5%). 모세관 진동 주기: 방울이 진동하지 않아 주기를 재지 못함(두 주기 동안 0점 4개 가운데 2개). 단일 소용돌이의 모양 차수 1.37(기준 1.5; 예산 6 h를 넘어 6.9 h).
  - **판정 불가.** 진동에서 σ × 4 주입 (iv): 주입하지 않은 실행도 주기를 내지 못함.
  - **평가하지 않음.** h = 1/80의 시험 1(추정 19 h, 상한 12 h 초과).
  - **보고.** 진동에 명시적 방식을 쓰면 한계의 3.1배에서 20걸음에 실패합니다.

  [2D level set과 2상 유동](packages/galerkin/level_set.md#2단계-반암시적-표면장력-경계면-보존-재거리화-jacobian-재사용).
