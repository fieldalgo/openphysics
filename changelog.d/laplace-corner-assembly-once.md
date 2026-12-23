# Changed

## English

- `galerkin`: **corner-charge assemblies integrate each distinct panel pair once.** Equal panels, panels that mirror each other in the coordinate axes and conductors given in another order repeat the same harmonic integrals; they are now kept and reused, under the same limits and off switch as the kept assemblies, in at most 54 MB. The matrices are bit-identical to before, checked on Linux with two OpenBLAS kernels and without AVX-512. [Reuse of identical assemblies](docs/packages/galerkin/laplace_corner_harmonic_assembly.md#reuse-of-identical-assemblies).

## 한국어

- `galerkin`: **모서리 전하 조립이 서로 다른 패널 쌍을 한 번씩만 적분합니다.** 같은 패널, 좌표축에 대해 거울상인 패널, 순서만 바뀐 도체는 같은 적분을 되풀이합니다. 이제 그 결과를 보관해 다시 쓰며, 보관하던 조립과 같은 한도와 끄기 설정을 따르고 최대 54 MB를 씁니다. 행렬은 전과 비트까지 같습니다. Linux에서 OpenBLAS 핵 둘과 AVX-512를 끈 경우로 확인했습니다. [같은 조립의 재사용](packages/galerkin/laplace_corner_harmonic_assembly.md#같은-조립의-재사용).
