# Fixed

## English

- Studio: **The 2D acoustics page balances the power of acoustic screens and shows the parts it does not edit.** A model with a screen (a cloth, a mesh, a film) had its screen's dissipation left out of the page's power balance, which then read "it does not balance" with a `W-POWER-BALANCE` warning although the run was right. The balance now adds the screens, and the values list each screen's dissipation and transfer impedance and a porous frame's share of the porous dissipation, which the balance does not count twice. Screens, bonded sheets and the frame's mounting have read-only rows in the tree. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: **2D 음향 화면이 막(스크린)의 전력을 수지에 넣고, 고치지 않는 부분도 보입니다.** 막(천, 망, 필름)이 있는 모델은 화면의 전력 수지에서 막의 소산이 빠져, 실행은 맞는데도 "it does not balance"와 `W-POWER-BALANCE` 경고가 나왔습니다. 이제 수지에 막을 더하고, 값 표에 막마다 소산과 전달 임피던스, 그리고 다공성 소산 가운데 골격의 몫을 적으며(수지에서 두 번 세지 않음), 막, 붙은 판, 골격 지지는 트리에 읽기 전용 행으로 보입니다. [작업 공간](packages/simcase/workspace.md).
