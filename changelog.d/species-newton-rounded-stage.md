# Fixed

## English

- `galerkin`: **species transport with data zero up to rounding finishes at fixed steps on every platform.** Such data drive the state to about 1e-32, where a stage's residual sits at the rounding of its own summands and a Newton step changes it by less than that: the line search found no decrease and the run raised (two such noises at fixed steps of 0.3 s on Linux, sin² t + cos² t − 1 on macOS). A stage whose every free residual is within 16 eps of its summands is now converged there. [Species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`: **반올림까지 0인 자료의 화학종 수송이 어느 플랫폼에서나 고정 단계로 끝납니다.** 그런 자료는 상태를 약 1e-32로 몰고, 거기서 단계의 잔차는 자기 합산 항의 반올림에 있고 Newton 걸음은 그것을 그보다 적게 바꿔서, 선 탐색이 감소를 찾지 못하고 실행이 예외를 냈습니다(Linux에서 0.3 s 고정 단계의 그런 잡음 둘, macOS에서 sin² t + cos² t − 1). 이제 모든 자유 잔차가 합산 항의 16 eps 안인 단계는 거기서 수렴한 것입니다. [화학종 수송](packages/galerkin/species_transport.md).
