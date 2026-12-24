# Fixed

## English

- An edge whose start the CAD worker took for another touching body's sample is turned by that sample, not by a new
  vertex at the kernel's point beside it: such a vertex left a corner of the contact twice, 5.9e-7 mm apart, and the
  rim open (NIST STC-07 e3 with a block cut by its copy, refused `rim`). The same model with NIST FTC-10 e2 now meshes.

## 한국어

- CAD 작업기가 맞닿은 다른 몸체의 샘플로 바꾼 모서리의 시작점은, 커널의 점에 새 꼭짓점을 만들지 않고 그 샘플로 방향을
  정합니다. 그 꼭짓점 때문에 접촉의 한 모퉁이가 5.9e-7 mm 떨어져 두 번 있었고 테두리가 열렸습니다(NIST STC-07 e3을
  그 사본으로 자른 블록, `rim`으로 거부). NIST FTC-10 e2로 만든 같은 모델은 이제 메시가 됩니다.
