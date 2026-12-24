# Fixed

## English

- `galerkin`, `simcase`: **the magnetic energy of 3D transient eddy currents comes from the flux density.** `magnetic_energy` of `solve_transient_eddy_current_3d` and `solve_circuit_eddy_current_3d` was formed from the vector potential, and lost its digits where that is almost only a gradient: a conductor of uneven conductivity under a voltage for a long time. It could be wrong by any factor and negative. It is now half the integral of the reluctivity times the squared flux density. Other results change by rounding only. [Limits](docs/packages/galerkin/circuit_eddy_current_3d.md).

## 한국어

- `galerkin`, `simcase`: **3D 과도 와전류의 자기 에너지를 자속밀도로 셉니다.** `solve_transient_eddy_current_3d`와 `solve_circuit_eddy_current_3d`의 `magnetic_energy`는 벡터 퍼텐셜로 계산했고, 그 퍼텐셜이 거의 기울기뿐이면 자릿수를 잃었습니다. 전도율이 고르지 않은 도체에 오래 전압을 건 경우입니다. 몇 배든 틀릴 수 있었고 음수도 나왔습니다. 이제 자기 저항률과 자속밀도 제곱의 곱을 적분한 값의 반입니다. 다른 결과는 반올림만큼만 바뀝니다. [한계](packages/galerkin/circuit_eddy_current_3d.md).
