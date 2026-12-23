# Changed

## English

- `galerkin`: **waveguide mode searches, drift–diffusion steps and the JAX and PyTorch solves no longer copy their sparse factor to learn its number type.** They read `lu.L.dtype`, for which SciPy builds copies of L and U that stay as long as the factor. The type now follows from the matrix; every result is unchanged to the bit. Peak memory: a mode search with 103,041 unknowns 0.77 to 0.47 GiB, a JAX gradient of a 3D heat solve with 24,389 nodes 1.27 to 1.04 GiB. The ordinary NumPy 3D heat, electric and elastic solves never read it and are unchanged.

## 한국어

- `galerkin`: **도파관 모드 탐색, 드리프트–확산 단계, JAX·PyTorch 풀이가 희소 인수의 수 자료형을 알려고 인수를 복사하지 않습니다.** 이전에는 `lu.L.dtype`을 읽었고, 이때 SciPy가 L과 U의 사본을 만들어 인수가 있는 동안 유지했습니다. 이제 자료형을 행렬에서 정하며, 모든 결과는 비트까지 같습니다. 최대 메모리: 미지수 103,041개의 모드 탐색 0.77 → 0.47 GiB, 절점 24,389개인 3D 열 풀이의 JAX 기울기 1.27 → 1.04 GiB. 일반 NumPy 3D 열·전기·탄성 풀이는 원래 이 값을 읽지 않으며 바뀌지 않습니다.
