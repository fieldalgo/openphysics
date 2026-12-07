# Added

## English

- `galerkin`: `solve_elasticity_3d` and `solve_thermoelasticity_3d` take `direct_fallback` (default `True`, the behaviour so far). With `False` and more than 10,000 free unknowns the iteration alone solves the system, whatever the supports' reach, nothing is factored, and a system that is not accepted or cannot be iterated (a spring interface, parts joined by less than a face) raises `ValueError` ("… direct_fallback is off, so nothing was factored"). It combines with `preconditioner="amg"` (AMG-preconditioned iteration, still nothing factored); AMG on a body reaching further than the default rule iterates is not validated. [Without a factorization](docs/packages/galerkin/elasticity3d.md#without-a-factorization-direct_fallbackfalse).

## 한국어

- `galerkin`: `solve_elasticity_3d`와 `solve_thermoelasticity_3d`가 `direct_fallback`(기본 `True`, 지금까지의 동작)을 받습니다. `False`이고 자유 미지수가 10,000개를 넘으면 지지에서 얼마나 멀리 뻗든 반복만으로 풀고 아무것도 분해하지 않으며, 받아들여지지 않았거나 반복에 넣을 수 없는 연립방정식(스프링 경계면, 면보다 작게 이어진 부품)은 `ValueError`를 냅니다("… direct_fallback is off, so nothing was factored"). `preconditioner="amg"`와 함께 쓸 수 있습니다(AMG 전처리 반복, 여전히 분해 없음). 기본 규칙이 반복하는 것보다 멀리 뻗는 물체의 AMG는 검증하지 않았습니다. [분해 없이 풀기](packages/galerkin/elasticity3d.md#분해-없이-풀기-direct_fallbackfalse).
