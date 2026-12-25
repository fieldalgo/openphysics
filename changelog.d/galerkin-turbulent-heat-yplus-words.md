# Changed

## English

- `galerkin`: **the wall-resolution warning of turbulent heat transfer names where its largest y⁺ is, and above y⁺ 20 says the wall heat flux is not usable.** At y⁺ 41 and Pr 7 the Nusselt number was 8 times too high, and the message used the same words as at y⁺ 1.9, where nothing was lost; the largest y⁺ is often at an inlet corner while the wall downstream is resolved. The boundary 20 is set post hoc from a review's heated channel. [2D turbulent forced-convection heat transfer](docs/packages/galerkin/turbulent_heat.md#limits).

## 한국어

- `galerkin`: **난류 열전달의 벽 해상 경고가 가장 큰 y⁺의 자리를 밝히고, y⁺ 20 위에서는 벽 열유속을 쓸 수 없다고 말합니다.** y⁺ 41, Pr 7에서 Nusselt 수가 8배 높았는데 메시지는 아무것도 잃지 않은 y⁺ 1.9와 같은 말이었습니다. 가장 큰 y⁺는 흔히 입구 모서리에 있고 아래쪽 벽은 해상되어 있습니다. 경계 20은 검토의 가열 수로에서 사후로 정했습니다. [2D 난류 강제 대류 열전달](packages/galerkin/turbulent_heat.md#한계).
