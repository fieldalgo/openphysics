# Changed

## English

- `meshloom`: **moving recovery's points off locked facets no longer tries a stuck point again while nothing near it has changed.** Each pass used to try every waiting point, most of them in vain, and searched every segment of the model each time. Meshes are the same to the last bit on the 28 inputs compared. On a part with 21,410 such points the step takes 7.3 s instead of 238 s. `stats` counts the attempts (`locked_tries`).

## 한국어

- `meshloom`: **복구가 넣은 점을 잠긴 facet에서 옮길 때, 막힌 점은 둘레가 바뀐 뒤에만 다시 시도합니다.** 전에는 회차마다 기다리는 점을 모두 다시 시도했고 대부분 헛일이었으며, 그때마다 모델의 모든 선분을 훑었습니다. 비교한 입력 28개에서 메시는 마지막 비트까지 같습니다. 그런 점이 21,410개인 부품에서 이 단계가 238초에서 7.3초로 줄었습니다. `stats`가 시도 횟수(`locked_tries`)를 셉니다.
