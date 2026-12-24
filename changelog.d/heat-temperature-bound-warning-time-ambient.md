# Changed

## English

- `galerkin`: **the heat solves' bound check reads an ambient temperature given as a callback of time.** A transient solve evaluates it at the stored times, so a constant callback gives the record of the scalar, and a varying one widens the bounds by its range. The check of a 3D solve now costs a fraction of a second on 100,000 nodes. Results are unchanged. [Strong convection on coarse meshes](docs/packages/galerkin/thermal_flux_robin.md).

## 한국어

- `galerkin`: **열 풀이의 범위 검사가 시간의 콜백으로 준 주변 온도를 읽습니다.** 과도 풀이는 저장한 시각에서 그 값을 구하므로, 상수 콜백은 스칼라와 같은 기록을 주고 변하는 콜백은 그 범위만큼 경계를 넓힙니다. 3D 풀이의 검사는 이제 절점 100,000개에서 1초도 걸리지 않습니다. 결과는 바뀌지 않습니다. [거친 망에서의 강한 대류](packages/galerkin/thermal_flux_robin.md).
