# Changed

## English

- `galerkin`: **`solve_cohesive_zone_2d` runs about 1.4 times faster.** The bordered system keeps one pattern, whose column order is found once. The results change within the solve's tolerance: by at most 3.5e-9 of the largest value in the tests. A step that is cut can be cut at another place; one of 14 paths then gave an external work 2.5e-5 away. An unstable path in coarse steps can end in another equilibrium, or be refused where it was answered and the other way round, as with any change of the column order.

## 한국어

- `galerkin`: **`solve_cohesive_zone_2d`가 약 1.4배 빨라졌습니다.** 테두리를 두른 연립방정식의 무늬를 고정해서 열의 순서를 한 번만 찾습니다. 결과는 풀이의 허용오차 안에서 달라집니다. 시험에서는 가장 큰 값의 3.5e-9 이하입니다. 나누어 푸는 걸음은 다른 자리에서 나뉠 수 있어서, 경로 14개 가운데 하나에서 외부 일이 2.5e-5만큼 달라졌습니다. 걸음이 거칠어 불안정한 경로는 다른 평형으로 가거나, 답하던 것이 거부로(또는 거꾸로) 바뀔 수 있습니다. 열의 순서를 바꾸면 늘 그렇습니다.
