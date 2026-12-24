# Added

## English

- `galerkin`, `simcase`: **an axisymmetric magnetic solve says when its mesh loses the flux of an iron core.** Around material of a large permeability the linear elements gave far too low an inductance and said nothing: 18 % too low for a long core of `mu_r = 1000` with ten elements across its radius, 47 % at 4000. `AxisymmetricFluxWarning`, and `W-AXISYMMETRIC-FLUX` in documents, names the share and the refinement needed. It covers magnetostatics, coil impedances and transient eddy currents; the values themselves do not change. [Flux beside a large permeability](docs/packages/galerkin/magnetostatics.md#flux-beside-a-large-permeability).

## 한국어

- `galerkin`, `simcase`: **축대칭 자기장 풀이가 메시가 철심의 자속을 잃으면 알립니다.** 투자율이 큰 재료 둘레에서 선형 요소가 인덕턴스를 훨씬 작게 내면서 아무 말도 하지 않았습니다. 반지름에 요소가 열 개인 `mu_r = 1000`의 긴 철심에서 18 %, 4000에서 47 % 작았습니다. `AxisymmetricFluxWarning`과 문서의 `W-AXISYMMETRIC-FLUX`가 그 몫과 필요한 메시를 말합니다. 정자기, 코일 임피던스, 과도 와전류에서 보며, 값 자체는 바뀌지 않습니다. [투자율이 큰 재료 옆의 자속](packages/galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속).
