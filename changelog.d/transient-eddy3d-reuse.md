# Changed

## English

- `galerkin`: **3D transient eddy currents with saturable iron no longer factor the same matrix twice.** A step starts from the last state of the step before, so its first Newton matrix is the one factored last, and in a steady state so are all the others. The factor is now used again when the matrix is the same. Results are bit-identical. A solenoid example of 200 steps takes 2.1 instead of 4.7 s. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md).

## 한국어

- `galerkin`: **포화 철이 있는 3D 과도 와전류가 같은 행렬을 두 번 인수분해하지 않습니다.** 걸음은 앞 걸음의 마지막 상태에서 시작하므로 첫 뉴턴 행렬이 마지막에 인수분해한 행렬과 같고, 정상 상태에서는 나머지도 모두 같습니다. 이제 행렬이 같으면 인수분해를 다시 씁니다. 결과는 비트까지 같습니다. 200걸음인 솔레노이드 예제가 4.7초에서 2.1초로 줄었습니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md).
