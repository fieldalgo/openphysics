# Fixed

## English

- `simcase`: **the thermal work terms of `solve_linear_elastic3d` check the length of a per-tetrahedron array.** `work_terms` called directly with a modulus, Poisson ratio or expansion array of the wrong length raised an indexing error or used the wrong values; it now raises `ValueError` naming the expected count. The solve itself already refused it in galerkin.

## 한국어

- `simcase`: **`solve_linear_elastic3d`의 열 일 항이 사면체별 배열의 길이를 확인합니다.** `work_terms`를 직접 호출하면서 길이가 맞지 않는 탄성계수, 푸아송비, 팽창계수 배열을 넘기면 인덱스 오류가 나거나 엉뚱한 값을 쓰던 것을, 이제는 기대하는 개수를 밝힌 `ValueError`로 거부합니다. 풀이 자체는 이미 galerkin에서 거부하고 있었습니다.
