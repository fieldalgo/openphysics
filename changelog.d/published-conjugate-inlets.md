# Changed

## English

- `simcase`: **the two published conjugate heat problems follow the inlet fix.** `published_conjugate_channel` starts with 6 mm of unheated duct, so its plate no longer loses 6 % of the heat through its end at the inlet: Nu = 5.403 instead of 5.412, for a published 5.385. `published_conjugate_square_duct` gives 3.651 on its fine mesh instead of 3.671, for 3.608, and accepts its three warnings with their sizes. [Published problems](docs/packages/simcase/published_problems.md).

## 한국어

- `simcase`: **공개된 공액 열전달 문제 둘을 입구 수정에 맞췄습니다.** `published_conjugate_channel`은 가열하지 않는 6 mm 덕트로 시작하므로, 판이 입구 쪽 끝으로 열의 6 %를 잃지 않습니다. 누셀트 수는 5.412가 아니라 5.403이고 문헌의 값은 5.385입니다. `published_conjugate_square_duct`는 고운 메시에서 3.671이 아니라 3.651이고(문헌 3.608), 경고 셋을 크기와 함께 인정합니다. [공개된 문제](packages/simcase/published_problems.md).
