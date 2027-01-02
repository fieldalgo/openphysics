# Fixed

## English

- `galerkin`, `simcase`: **the iterative 3D Stokes solve no longer stops, or comes back wrong, across a viscosity contrast.** `solver="minres"` and `"minres-amg"` (`flow.stokes3d`) refused a small inclusion 1e4 times more viscous after 5,000 iterations, and two layers of ratio 1e6 were 2.1e-4 off. MINRES was restarted hundreds of times and judged by a residual that hides the thin fluid. It now goes on without restarts and is judged by both residuals: the inclusion takes 440 iterations, and eleven registered cases of ratio 1e-6 to 1e6 agree with the direct solve to 1e-6 or better. Results with one viscosity are the same to the bit. **Results with two or more change within the tolerance**, by up to 1.1e-5 in the cases compared, more only where they were wrong. Many separate inclusions of a large contrast can still reach the limit and are refused. [MINRES across a viscosity contrast](docs/packages/galerkin/stokes3d.md#minres-across-a-viscosity-contrast).

## 한국어

- `galerkin`, `simcase`: **3D Stokes의 반복 풀이가 점도 차이가 큰 곳에서 멈추거나 틀린 값을 내지 않습니다.** `solver="minres"`와 `"minres-amg"`(`flow.stokes3d`)는 1e4배 점성인 작은 포함물을 5,000회 뒤에 거부했고, 비가 1e6인 두 층에서는 2.1e-4만큼 틀렸습니다. MINRES가 수백 번 다시 시작했고, 묽은 유체의 오차를 가리는 잔차로 판정했기 때문입니다. 이제 재시작 없이 이어지고 두 잔차로 판정합니다. 포함물은 440회면 되고, 비 1e-6–1e6의 등록한 열한 사례가 직접 풀이와 1e-6 안에서 맞습니다. 점도가 하나인 결과는 비트까지 같습니다. **점도가 둘 이상인 결과는 허용 오차 안에서 바뀝니다.** 비교한 사례에서 1.1e-5까지였고, 틀렸던 곳에서만 더 큽니다. 점도 차이가 큰 포함물이 많이 떨어져 있으면 여전히 한도에 걸려 거부될 수 있습니다. [점도가 다른 영역의 MINRES](packages/galerkin/stokes3d.md#점도가-다른-영역의-minres).
