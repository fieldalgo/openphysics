# Added

## English

- `simcase`: **a 2D delamination whose arms are meshed too coarsely says so.** Linear triangles are too stiff in bending: with one or two through an arm the largest force came out up to 3.5 times too large, mostly without a word. `mechanics.cohesive2d` now gives `W-P1-LOCKING` with the estimated error and the elements to use. On 67 new random documents it told all 44 whose force or crack growth was wrong. The results are unchanged. [Arms that are too stiff](docs/packages/simcase/mechanics_cohesive2d.md#warning-arms-that-are-too-stiff).

## 한국어

- `simcase`: **팔의 메시가 너무 성긴 2D 박리 계산이 이를 알립니다.** 1차 삼각형은 굽힘에 너무 뻣뻣합니다. 팔 두께에 하나나 둘이면 최대 힘이 3.5배까지 크게 나왔고, 대부분 아무 말이 없었습니다. 이제 `mechanics.cohesive2d`가 추정한 오차와 써야 할 요소 수를 적은 `W-P1-LOCKING`을 냅니다. 새 무작위 문서 67개에서 힘이나 균열 성장이 틀린 44개를 모두 알렸습니다. 결과는 바뀌지 않습니다. [너무 뻣뻣한 팔](packages/simcase/mechanics_cohesive2d.md#너무-뻣뻣한-팔의-경고).
