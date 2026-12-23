# Fixed

## English

- CAD meshing: **when a sampling refuses a sphere face for a turned triangle, every sphere face it found turned
  is seeded again in the next sampling, not one face per sampling.** The public NIST CTC-02 (AP203) has ten
  like sphere corners, each with one of its 126 kernel triangles turned. Seeded one at a time, the model was
  sampled ten times (about 190 s) and still refused at the first corner, past the 8 tries. It is now sampled
  twice and gives its PLC. The tries count samplings again (at most 8, as before). A model whose first sampling
  refuses no face is sampled exactly as before.

## 한국어

- CAD 메시: **한 번의 나눔이 뒤집힌 삼각형 때문에 구 면을 거부하면, 그 나눔에서 뒤집힌 것으로 찾은 구 면을
  모두 다음 나눔에서 한꺼번에 다시 심습니다. 한 번에 한 면씩 심지 않습니다.** 공개 NIST CTC-02(AP203)에는
  같은 구 모서리가 열 개 있고, 각각 커널 삼각형 126개 가운데 하나가 뒤집혀 있습니다. 한 면씩 심으면 모델을
  열 번 나누고(약 190 s) 8번의 시도를 넘겨 첫 모서리에서 여전히 거부되었습니다. 이제 두 번 나누어 PLC를
  냅니다. 시도는 다시 나눈 횟수로 셉니다(전과 같이 많아야 8번). 첫 나눔이 어떤 면도 거부하지 않는 모델은
  전과 똑같이 나눕니다.
