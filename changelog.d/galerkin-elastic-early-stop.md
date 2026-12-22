# Changed

## English

- `galerkin`: **a 3D elastic solve that will end in the factorization gets there sooner.** Above 10,000 free unknowns the iteration's first solve now stops at three fifths of the iteration cap when the direct factorization can follow; before, it ran to the cap and was then discarded. A first solve that needs more leaves too few iterations for the correction every accepted result must pass. A solve whose first solve converges within the limit has the same bits as before, and the factorization's result is unchanged. In the systems measured, no accepted first solve took more than 0.51 of the cap; one that converged past three fifths and whose correction then took less than two thirds as many iterations would now be factored instead. A system whose correction, not its first solve, reaches the cap still costs the whole cap. With `direct_fallback=False` the iteration still runs to the cap. [3D elasticity](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin`: **분해로 끝날 3D 탄성 풀이가 더 일찍 분해로 넘어갑니다.** 자유 미지수가 10,000개를 넘을 때, 직접 분해로 넘어갈 수 있으면 반복법의 첫 풀이가 반복 상한의 5분의 3에서 멈춥니다. 전에는 상한까지 돈 뒤 버렸습니다. 첫 풀이가 그보다 많이 들면, 결과를 받아들이기 전에 꼭 거치는 보정에 남는 반복이 모자랍니다. 첫 풀이가 그 안에 수렴하는 풀이는 전과 비트까지 같고, 분해의 결과도 그대로입니다. 측정한 계에서 받아들여진 첫 풀이는 상한의 0.51을 넘지 않았습니다. 첫 풀이가 5분의 3을 넘어 수렴하고 보정이 그 3분의 2보다 적게 드는 계가 있다면 이제는 분해로 풉니다. 첫 풀이가 아니라 보정이 상한에 닿는 계는 여전히 상한만큼 듭니다. `direct_fallback=False`이면 전처럼 상한까지 반복합니다. [3D 탄성](packages/galerkin/elasticity3d.md).
