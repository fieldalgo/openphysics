# Changed

## English

- `galerkin`: transient flows (2D, 3D) and steady species transport close the balance of the whole body to 1e-10 of its largest term. Newton's stop bounds each row, and the balance adds the rows up, so a converged step could leave a few 1e-10. A step (or a steady species solve) that does takes one Newton solve more, at most one. Runs whose balance already closed keep every bit; the others move by at most 1e-8 of the largest velocity or concentration in the cases measured. Two criteria recorded as "registered, not met" hold now: the momentum balance of the transient flow examples and the closure of the shipped species channel. [Transient flow](docs/packages/galerkin/transient_navier_stokes.md#balance-of-the-whole-fluid-in-a-step), [species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`: 과도 유동(2D, 3D)과 정상 화학종 이동이 전체 수지를 가장 큰 항의 1e-10 안으로 맞춥니다. Newton은 행마다 한계를 두고 멈추는데 수지는 행의 합이어서, 수렴한 단계도 몇 1e-10만큼 어긋날 수 있었습니다. 그런 단계(또는 정상 화학종 풀이)는 Newton을 많아야 한 번 더 풉니다. 수지가 이미 맞던 계산은 비트까지 그대로이고, 나머지는 잰 경우에서 가장 큰 속도나 농도의 1e-8 이하만 바뀝니다. «등록, 미충족»이던 기준 둘, 곧 과도 유동 예제의 운동량 수지와 배포 화학종 채널의 닫힘이 이제 충족합니다. [과도 유동](packages/galerkin/transient_navier_stokes.md#단계-안에서-유체-전체의-수지), [화학종 이동](packages/galerkin/species_transport.md).
