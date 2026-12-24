# Fixed

## English

- Docs and tests: **why the first CalculiX comparison of the spinning block missed three bending shifts.** The page of `galerkin.rotating_modes3d` blamed the 60 modes of CalculiX's Coriolis step; the cause was its threads. CalculiX 2.21 on four threads gave wrong frequencies, without a message, in 18 of 72 repeated runs. Both generators of the stored values now hold it to one thread, and recomputed on one thread every stored value is the same bit for bit. [Bent by the spin](docs/packages/galerkin/rotating_modes3d.md#bent-by-the-spin).

## 한국어

- 문서와 시험: **회전 블록의 첫 CalculiX 비교가 굽힘 이동량 셋을 놓친 까닭.** `galerkin.rotating_modes3d`의 문서는 CalculiX 코리올리 단계의 60모드를 원인으로 적었지만, 원인은 스레드였습니다. 네 스레드의 CalculiX 2.21은 되풀이한 72번 중 18번에서 아무 말 없이 틀린 진동수를 냈습니다. 이제 저장값의 두 생성기가 CalculiX를 한 스레드로 돌리며, 한 스레드로 다시 계산한 저장값은 모두 비트까지 같습니다. [회전으로 휜 경우](packages/galerkin/rotating_modes3d.md#회전으로-휜-경우).
