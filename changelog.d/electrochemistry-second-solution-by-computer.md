# Changed

## English

- Docs: **the 2D electrochemistry page says that whether a step reaches a second solution depends on the computer.** The same document can be refused with `E-SOLVE-STOPPED` on one computer and answered with `W-NEGATIVE-CONCENTRATION` on another (the accelerating cell's 10 s step from 0 V: refused on Linux, warned on macOS); both mean: take smaller steps. [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#limitations).

## 한국어

- 문서: **2D 전기화학 문서가 한 단계가 두 번째 해에 닿는지가 컴퓨터에 달려 있다고 적습니다.** 같은 문서가 어떤 컴퓨터에서는 `E-SOLVE-STOPPED`로 거절되고 다른 컴퓨터에서는 `W-NEGATIVE-CONCENTRATION`과 함께 답이 나올 수 있습니다(스스로 빨라지는 전지의 0 V에서 시작한 10 s 단계: Linux에서 거절, macOS에서 경고). 둘 다 «단계를 줄이라»는 뜻입니다. [2D 전기화학](packages/simcase/electrochemistry2d.md#한계).
