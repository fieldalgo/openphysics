# Added

## English

- `galerkin`: `solve_elasticity_3d` and `solve_thermoelasticity_3d` take `direct_fallback` (default `True`, the behaviour so far). With `False` and more than 10,000 free unknowns the iteration alone solves the system, whatever the supports' reach, nothing is factored, and a system that is not accepted or cannot be iterated (a spring interface, parts joined by less than a face) raises `ValueError` ("… direct_fallback is off, so nothing was factored"). [Without a factorization](docs/packages/galerkin/elasticity3d.md#without-a-factorization-direct_fallbackfalse).

## 한국어

- `galerkin`: `solve_elasticity_3d`와 `solve_thermoelasticity_3d`가 `direct_fallback`(기본 `True`, 지금까지의 동작)을 받습니다. `False`이고 자유 미지수가 10,000개를 넘으면 지지에서 얼마나 멀리 뻗든 반복만으로 풀고 아무것도 분해하지 않으며, 받아들여지지 않았거나 반복에 넣을 수 없는 연립방정식(스프링 경계면, 면보다 작게 이어진 부품)은 `ValueError`를 냅니다("… direct_fallback is off, so nothing was factored"). [분해 없이 풀기](packages/galerkin/elasticity3d.md#분해-없이-풀기-direct_fallbackfalse).
