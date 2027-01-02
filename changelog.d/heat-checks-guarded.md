# Fixed

## English

- A heat check that fails after the solve no longer costs the solved answer: any error of `W-HEAT-RESOLUTION` (2D and 3D), `W-SOURCE-RESOLUTION` or `W-CONVECTION-CORNER` (an IndexError, a TypeError, a MemoryError outside the second solve) now leaves one `W-CHECK-FAILED` with its reason, and the answer is unchanged, bit for bit, in every kind that makes these checks. A refusal is still a refusal.

## 한국어

- 풀이 뒤에 실패한 열 검사가 이제 풀린 답을 잃게 하지 않습니다. `W-HEAT-RESOLUTION`(2D와 3D), `W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER`의 어떤 오류(IndexError, TypeError, 두 번째 풀이 밖의 MemoryError)든 까닭을 적은 `W-CHECK-FAILED` 하나를 남기고, 이 검사를 하는 모든 종류에서 답은 비트까지 그대로입니다. 거부는 여전히 거부입니다.
