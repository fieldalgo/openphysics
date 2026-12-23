# Fixed

## English

- galerkin: **default reaction orders follow the order rule.** In `solve_species_transport` a default order |ν| that is not a whole number and is below 1 (O2 in H2 + 0.5 O2 → H2O) is refused as a given order is, since the rate's derivative is unbounded at c = 0. Give the orders explicitly.

## 한국어

- galerkin: **기본 반응 차수도 차수 규칙을 따릅니다.** `solve_species_transport`에서 정수가 아니고 1보다 작은 기본 차수 |ν|(H2 + 0.5 O2 → H2O의 O2)는 준 차수처럼 거부합니다. c = 0에서 속도의 도함수가 유계가 아니기 때문입니다. 차수를 명시하십시오.
