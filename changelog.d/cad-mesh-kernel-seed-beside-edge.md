# Fixed

## English

- CAD meshing: **a kernel seed off its trimmed face beside an edge is moved onto the face even when the kernel's own triangle at it is not folded.** The seeding moved such a seed only from the kernel's folded triangles. On a concave sphere corner where three R5 fillets meet (the public NIST CTC-04 face 14302), the kernel's triangle at a seed 0.164 mm across an edge was not folded. The triangles made from it folded only once the edge was sampled, and the face was refused `surface`. The corners of the kernel's triangles that touch an edge are now asked as well, each once. No other mesh changes.

## 한국어

- CAD 메시: **모서리 옆에서 잘린 면 밖에 놓인 커널 씨앗을, 그 점의 커널 삼각형이 접히지 않았어도 면 위로 옮깁니다.** 표본은 이런 씨앗을 커널의 접힌 삼각형에서만 옮겼습니다. 반지름 5의 필렛 셋이 만나는 오목한 구 구석(공개 NIST CTC-04 면 14302)에서는, 모서리를 0.164 mm 넘은 씨앗의 커널 삼각형이 접히지 않았습니다. 그 씨앗으로 만든 삼각형은 모서리에 표본을 놓은 뒤에야 접혔고, 면은 `surface`로 거부되었습니다. 이제 모서리에 닿는 커널 삼각형의 꼭짓점도 한 번씩 묻습니다. 다른 메시는 바뀌지 않습니다.
