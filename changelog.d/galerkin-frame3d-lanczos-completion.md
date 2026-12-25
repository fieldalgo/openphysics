# Fixed

## English

- galerkin: **above 3000 free unknowns, where the diagonal-pivot LDLᵀ is refused, the Lanczos count of a large-displacement frame no longer lets a missed copy of a repeated eigenvalue through unchecked.** After its first count, a direct question asks for the smallest eigenvalue of K_s + τ V Vᵀ (V the negative eigenvectors found, τ = 2 |λ_min|); a negative one joins V and the count, and the question is asked again, at most 8 times. When K is symmetric (dead loads), the sign of det K from the path's LU must equal (−1)^count. A count that fails either check stops the solve with `FrameNonlinearError` naming the state. On 700 held-out matrices of equal or nearly equal blocks the first count was wrong 25 or 26 times (by OpenBLAS kernel) and the completed count never. It is still not a proof: an even number of missed eigenvalues that the question does not find within ARPACK's tolerance stays possible. The question costs a median 1.4 times the first count. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **자유 미지수 3000개 위에서 대각 피벗 LDLᵀ를 쓸 수 없을 때, 큰 변위 골조의 Lanczos 개수가 겹친 고유값의 한 벌을 놓친 채 지나가지 않습니다.** 첫 개수 뒤에 K_s + τ V Vᵀ(V는 찾은 음의 고유벡터, τ = 2 |λ_min|)의 가장 작은 고유값을 직접 묻습니다. 음수이면 V와 개수에 더하고 다시 묻습니다(최대 8번). K가 대칭이면(사하중) 경로의 LU에서 얻은 det K의 부호가 (−1)^개수와 같아야 합니다. 어느 검사든 통과하지 못한 개수는 그 상태를 밝힌 `FrameNonlinearError`로 풀이를 멈춥니다. 같거나 거의 같은 블록으로 된 미리 정해 둔 검증 행렬 700개에서 첫 개수는 (OpenBLAS 커널에 따라) 25번 또는 26번 틀렸고 보완한 개수는 한 번도 틀리지 않았습니다. 그래도 증명은 아닙니다: 직접 묻기가 ARPACK의 허용오차 안에서 찾지 못하는 짝수 개의 놓친 고유값은 여전히 있을 수 있습니다. 직접 묻기에는 첫 개수 시간의 중앙값 1.4배가 듭니다. [3D 골조](packages/galerkin/frame3d.md).
