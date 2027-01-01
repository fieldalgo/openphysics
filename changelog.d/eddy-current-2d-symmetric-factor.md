# Changed

## English

- `galerkin`: **2D eddy-current solves of 10,000 unknowns and more factor some 300 times faster in a fifth of the memory.** The complex symmetric operator is now factored in SuperLU's symmetric mode with the same minimum-degree order and the same fill: the shipped two-bar example (21,026 unknowns) takes 0.1 s per factor instead of about 30 s and peaks at 225 MB instead of 1,010 MB, so `examples/simcase/busbar_losses.py` runs in seconds instead of about four minutes. Backward errors stay at 4e-17 to 6e-16 (copper, a relative permeability of 1000, 200 kHz to 1 MHz, 0.01 Hz, a conductivity contrast of 1e6), and the bars' losses agree to nine digits. The answers differ from before in the last bits. [2D eddy currents](docs/packages/galerkin/eddy_current.md).

## 한국어

- `galerkin`: **미지수 10,000개 이상의 2D 와전류 풀이가 약 300배 빠르게, 메모리 5분의 1로 분해됩니다.** 복소 대칭 연산자를 같은 최소 차수 순서, 같은 채움으로 SuperLU의 대칭 모드에서 분해합니다. 출하된 두 막대 예제(미지수 21,026개)는 분해 한 번에 약 30 s 대신 0.1 s, 최대 메모리 1,010 MB 대신 225 MB이고, `examples/simcase/busbar_losses.py`가 약 4분 대신 몇 초에 돕니다. 역오차는 4e-17~6e-16 그대로이고(구리, 상대 투자율 1000, 200 kHz~1 MHz, 0.01 Hz, 전도도 대비 1e6), 막대의 손실은 9자리까지 같습니다. 답은 마지막 비트에서 전과 다릅니다. [2D 와전류](packages/galerkin/eddy_current.md).
