# Changed

## English

- `galerkin`, `simcase`: **explicit dynamics, Richards flow and geometries of many spheres take less time, with the same results to the bit.** The stable step of `solve_explicit_dynamics_3d` no longer computes an eigenvalue for elements that are proved to lie below the largest (a bar of 61,000 tetrahedra 51 s, not 97). `solve_richards` takes the powers of the van Genuchten laws once (a fifth less). A component of 400 separate spheres is prepared in under a second, not a minute. A sweep or an uncertainty study builds the slot table of its document kind once, a tenth of its time on a small slab.

## 한국어

- `galerkin`, `simcase`: **양해 동역학, Richards 유동, 구가 많은 형상이 더 빨라졌고 결과는 비트까지 같습니다.** `solve_explicit_dynamics_3d`의 안정 시간 간격은 가장 큰 값보다 작다고 증명된 요소의 고윳값을 더는 셈하지 않습니다(사면체 61,000개의 막대가 97초에서 51초). `solve_richards`는 van Genuchten 식의 거듭제곱을 한 번만 셈합니다(5분의 1 줄어듦). 떨어진 구 400개의 형상은 1분이 아니라 1초 안에 준비됩니다. 매개변수 훑기와 불확실성 분석은 문서 종류의 슬롯 표를 한 번만 만듭니다(작은 판에서 시간의 10분의 1).
