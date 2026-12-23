# Changed

## English

- `galerkin`: **waveguide mode searches hold about half the factor memory.** The searches read the number type from SuperLU's factor, and SciPy answered by copying both factors into new matrices that it kept as long as the factor. The type now comes from the matrix. The same read is gone from the sparse solve behind the JAX and PyTorch derivatives. Results are bit-identical.

## 한국어

- `galerkin`: **도파로 모드 탐색이 쥐는 인자 메모리가 약 절반으로 줄었습니다.** 탐색이 수의 자료형을 SuperLU 인자에서 읽었는데, SciPy는 그때 두 인자를 새 행렬로 복사해 인자와 함께 계속 쥐고 있었습니다. 이제 자료형을 원래 행렬에서 읽습니다. JAX·PyTorch 미분에 쓰는 희소 풀이에서도 같은 읽기를 없앴습니다. 결과는 비트까지 같습니다.
