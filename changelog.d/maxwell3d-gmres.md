# Added

## English

- `galerkin`: **the order-1 driven Maxwell solve has an iterative option, `solver="gmres"`.** `solve_time_harmonic_electric_field_3d` and `scattering_matrix_3d` can solve each drive by right-preconditioned GMRES with the auxiliary-space (Hiptmair–Xu) preconditioner of the 3D eddy-current solver built on K + k0² M_|ε| (needs the `galerkin[amg]` extra), accepted on the true residual (`relative_tolerance`, default 1e-10). Registered before the code: it agrees with the direct solve to 6.5e-10 in the field and 4.0e-11 in S on five guides (empty, dielectric and lossy slabs, absorbing end), and a guide of 756,888 unknowns solves in 2,597 s and 8.06 GiB on one thread, closer to the closed form than the m = 12 direct solve (5.1e-4 against 2.0e-3). **Registered, not met:** the iteration count grows 1.71 and then 3.46 times per halving of the mesh (gate 1.5). Order 2 is refused; the default stays `solver="direct"`. [Driven 3D electric field](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: **1차 구동 Maxwell 풀이에 반복 옵션 `solver="gmres"`가 생겼습니다.** `solve_time_harmonic_electric_field_3d`와 `scattering_matrix_3d`가 구동마다 3D 와전류 풀이기의 보조 공간(Hiptmair–Xu) 전처리를 K + k0² M_|ε| 위에 만들어 쓰는 우전처리 GMRES로 풀 수 있습니다(`galerkin[amg]` 추가 설치 필요). 진짜 잔차(`relative_tolerance`, 기본 1e-10)로 받아들입니다. 코드보다 먼저 등록한 기준대로 도파관 다섯 개(빈 관, 유전판, 손실 판, 흡수 끝)에서 직접 풀이와 장 6.5e-10, S 4.0e-11 안에서 일치하고, 미지수 756,888개 도파관을 1스레드 2,597 s·8.06 GiB에 풀어 m = 12 직접 풀이보다 닫힌 꼴에 가깝습니다(5.1e-4 대 2.0e-3). **등록, 미충족:** 반복 수가 메시를 반으로 줄일 때 1.71배, 이어서 3.46배 늘었습니다(기준 1.5). 2차는 거부하며 기본값은 계속 `solver="direct"`입니다. [3D 구동 전기장](packages/galerkin/maxwell3d.md#반복-풀이gmres).
