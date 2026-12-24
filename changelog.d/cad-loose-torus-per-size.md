# Changed

## English

- CAD worker: **a loosely fitted torus face is judged at each mesh size of a request.** Which faces are sampled on
  their splines depends on the curve tolerance and the first chord of each size, so the contact refusal on such a face
  is now made per size. Every line of an `--h-list` reply stays what that size alone answers.

## 한국어

- CAD 작업기: **느슨하게 맞춘 토러스 면을 요청의 메시 크기마다 따로 판정합니다.** 어느 면을 스플라인 위에서 표본할지는
  크기마다의 곡선 허용오차와 첫 chord에 달려 있으므로, 그런 면 위 접촉의 거부도 이제 크기마다 합니다. `--h-list` 응답의
  각 줄은 그 크기만 물었을 때의 답과 같습니다.
