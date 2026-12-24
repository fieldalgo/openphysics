# Changed

## English

- `galerkin`, `simcase`: **the advice of a coarse first step names a growth factor that reaches 5 %, and a lower bound on the first step.** "Steps growing by at most a factor of two" left about 13 % for good. Measured post hoc on the limiting-current cell (first step 0.5 s, to 60 s), the later steps settle at 13, 7.5, 4.9, 3.4 and 1.8 % for growth factors 2, 1.5, 1.3, 1.2 and 1.1. The words and the page now advise at most 1.2, with that table. They also say that the cells at the electrode must be smaller than sqrt(D dt) of the first step: a shorter first step is made wrong by the mesh, which its halves do not show. [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#results).

## 한국어

- `galerkin`, `simcase`: **성긴 첫 단계의 권고가 5 %에 이르는 증가율과 첫 단계의 하한을 적습니다.** "많아야 두 배씩 커지는 단계"로는 오차가 13 % 근처에 머물렀습니다. 한계 전류 셀(첫 단계 0.5 s, 60 s까지)에서 사후로 재 보니, 증가율 2, 1.5, 1.3, 1.2, 1.1에서 이후 단계는 13, 7.5, 4.9, 3.4, 1.8 %에 자리 잡았습니다. 이제 경고와 문서는 그 표와 함께 많아야 1.2배를 권합니다. 또 전극의 셀은 첫 단계의 sqrt(D dt)보다 작아야 한다고 적습니다. 그보다 짧은 첫 단계는 메시 때문에 틀리며, 반 단계는 이를 보이지 않습니다. [2D 전기화학](packages/simcase/electrochemistry2d.md#결과).
