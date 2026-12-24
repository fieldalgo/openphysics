# Added

## English

- `physmat`: `fr4_in_plane` has a thermal conductivity: none → 0.8512 W/(m K), for heat along a laminate without copper. The source is NIST's fit for G-10 CR in the warp direction, and an independent measurement on a printed board gives 0.81 (5.0 % apart). A heat document that names `physmat:fr4_in_plane` was refused until now for want of this value. No other value changes. The remarks and the page now say how far four values may be off: the conductivity of FR-4 across the board, the specific heats of FR-4 and `aluminum_6061_t6`, and the conductivity of `structural_steel`, which is a design equation. [Limits](docs/packages/physmat/overview.md#thermal-and-mechanical-records-sourced-29315-k).

## 한국어

- `physmat`: `fr4_in_plane`에 열전도율이 생겼습니다: 없음 → 0.8512 W/(m K). 구리가 없는 적층판의 면을 따라 흐르는 열에 대한 값입니다. 출처는 NIST의 G-10 CR 날실 방향 식이고, 인쇄 기판을 따로 잰 값은 0.81입니다(5.0 % 차이). `physmat:fr4_in_plane`을 쓰는 열 문서는 지금까지 이 값이 없어 거부되었습니다. 다른 값은 바뀌지 않습니다. 네 값이 얼마나 틀릴 수 있는지도 레코드의 설명과 문서에 적었습니다. FR-4의 두께 방향 열전도율, FR-4와 `aluminum_6061_t6`의 비열, 그리고 설계 식인 `structural_steel`의 열전도율입니다. [한계](packages/physmat/overview.md#열기계-물성-레코드-출처-있음-29315-k).
