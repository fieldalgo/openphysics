# Changed

## English

- `galerkin` docs and tests: **the stated causes of the conjugate heat criteria not met, 2D and 3D, are tested.** The earlier verdicts and thresholds stay as recorded. New tests: `tests/galerkin/test_conjugate_heat_causes.py` and `test_conjugate_heat3d_causes.py`. Confirmed causes:
  - the do-nothing outlet: an outlet traction of Poiseuille flow gives `4.4e-15` of the span (re-registered with the result known);
  - V2c-2's insulated edges: exact edge data make P1 SUPG nodally exact to `4.4e-16`;
  - P1 converging from below on the 2D chip: level 3 meets the 1% criterion at `0.37%`;
  - the undeveloped 4 mm duct: an 8 mm duct's bulk gradient is within `0.06%`;
  - the 3D chip's mesh refusal: with the GMRES flow, V6 runs at `l = 2`.

  Not established: the V6′ chip rise in 3D (graded meshes cut the P1–P2 gap from 22% to 13.4%, the bound being 11%), the P1 SUPG order in 2D (the error arises at the outlet flux condition), and the slab orders in 3D (refined depth restores P1, not the conjugate slab's P2, 2.66). New criteria registered and not met, with their numbers: the 2D chip's P2 ratio 2.76 and P1 bulk ratio 0.52 (differences at rounding); the 3D slabs' Nusselt numbers and the conjugate slab's P2 order; the 8 mm duct's upper bound 3.608, exceeded by `0.044%`; the 3D chip's P2 bulk ratio 0.17 and P1–P2 gap `3.85%`. [Conjugate heat](docs/packages/galerkin/conjugate_heat.md#causes-of-the-criteria-not-met), [3D](docs/packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met).

## 한국어

- `galerkin` 문서와 시험: **2D·3D 공액 열전달에서 채우지 못한 기준에 적힌 원인을 시험했습니다.** 앞선 판정과 임계값은 기록된 그대로입니다. 새 시험: `tests/galerkin/test_conjugate_heat_causes.py`와 `test_conjugate_heat3d_causes.py`. 확인한 원인:
  - do-nothing 출구: Poiseuille 유동의 출구 견인력을 주면 폭의 `4.4e-15`(결과를 알고 다시 등록);
  - V2c-2의 단열 변: 정확한 변 자료를 주면 P1 SUPG가 `4.4e-16`까지 절점 정확;
  - 2D 칩에서 아래에서 수렴하는 P1: 3단계에서 1% 기준을 `0.37%`로 충족;
  - 덜 발달한 4 mm 덕트: 8 mm 덕트의 혼합 평균 기울기가 `0.06%` 이내;
  - 3D 칩의 메시 거부: GMRES 유동으로 V6이 `l = 2`에서 풀림.

  확립되지 않은 원인: 3D V6′ 칩 상승(조인 메시로 P1–P2 차가 22%에서 13.4%로, 한도 11%), 2D P1 SUPG 차수(오차는 출구 열유속 조건에서 생김), 3D 평판 차수(깊이 세분으로 P1은 회복하지만 공액 평판의 P2는 2.66). 새로 등록했지만 충족하지 못한 기준(숫자와 함께): 2D 칩의 P2 비 2.76과 P1 혼합 평균 비 0.52(차이는 반올림); 3D 평판의 Nusselt 수와 공액 평판의 P2 차수; 8 mm 덕트의 상한 3.608을 `0.044%` 넘음; 3D 칩의 P2 혼합 평균 비 0.17과 P1–P2 차 `3.85%`. [공액 열전달](packages/galerkin/conjugate_heat.md#기준을-채우지-못한-원인), [3D](packages/galerkin/conjugate_heat3d.md#기준을-채우지-못한-원인).
