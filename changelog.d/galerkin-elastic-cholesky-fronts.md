# Changed

## English

- `galerkin`: **direct solves of 3D elasticity are several times faster.** On all but small, thin and slender meshes the stiffness is factored by dense blocks on the separators of the mesh (a multifrontal Cholesky method on SciPy's LAPACK and BLAS) in place of SuperLU: 35 s becomes 5 s for a crack of 65,000 unknowns, 38 s becomes 3 s for a cube of 64,000, with 0.2 to 0.6 of the numbers held. Results change at rounding level there. [Method and timings](docs/packages/galerkin/elasticity3d.md#factor-ordering).

## 한국어

- `galerkin`: **3D 탄성의 직접 풀이가 몇 배 빨라졌습니다.** 작거나 얇거나 가는 메시가 아니면 강성 행렬을 SuperLU 대신 메시의 분리자마다 밀집 블록으로 분해합니다(SciPy의 LAPACK과 BLAS를 쓰는 다중 프런트 촐레스키). 미지수 65,000개인 균열은 35초에서 5초로, 64,000개인 정육면체는 38초에서 3초로 줄고, 담는 수는 0.2–0.6배입니다. 그런 결과는 반올림 수준에서 바뀝니다. [방법과 시간](packages/galerkin/elasticity3d.md#분해-순서).
