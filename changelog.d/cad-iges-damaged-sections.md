# Fixed

## English

- CAD worker: **an IGES file with a damaged Global section is refused instead of read in another unit**, with `CAD_IMPORT` `read` and `params` `section` `G`. With two of its cards swapped, a 1000 mm³ box came in as 1.6 × 10⁻¹¹ mm³, the unit taken from another field. A model space scale that is not a number is refused with `CAD_IMPORT` `units` (`scale` `null`); it was read as 1. A Directory section with a card missing, doubled or out of place is refused too (`section` `D`); a solid could disappear without a word. A Global string whose declared length is near 2⁶⁴ no longer stops the worker.

## 한국어

- CAD 작업기: **Global 구역이 손상된 IGES 파일을 다른 단위로 읽지 않고 거부합니다.** `CAD_IMPORT` `read`이며 `params`는 `section` `G`입니다. 카드 두 장이 뒤바뀐 1000 mm³ 상자가 다른 칸을 단위로 읽어 1.6 × 10⁻¹¹ mm³로 들어왔습니다. 숫자가 아닌 모델 공간 축척은 1로 읽던 것을 `CAD_IMPORT` `units`(`scale` `null`)로 거부합니다. 디렉터리 구역의 카드가 빠지거나 겹치거나 자리를 벗어난 파일도 거부합니다(`section` `D`). 전에는 솔리드가 말없이 사라질 수 있었습니다. 선언한 길이가 2⁶⁴에 가까운 Global 문자열이 작업기를 멈추던 일도 고쳤습니다.
