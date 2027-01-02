# Added

## English

- `thermal.steady3d` and `thermal.transient3d`, alone and in the 3D chains of a multiphysics document, and `mechanics.transient_thermoelastic3d` now warn of bodies that meet along an edge or at a point only (`W-CONTACT-WITHOUT-AREA`). Such a contact has no area, but linear elements let heat through: a block that only radiates came out 1.6 K warm for 671 K without a word. Where there is such a contact the run solves once more with it open and says what the temperatures would be. The answers are unchanged, and a model without such a contact is not solved again. The heat of `joule.steady3d`, `joule.transient3d`, `mechanics.thermoelastic3d` on its own, `thermal.conjugate3d` and the 2D heat documents are not checked. See [bodies that meet along an edge or at a point](docs/packages/simcase/thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point).

## 한국어

- `thermal.steady3d`와 `thermal.transient3d`가 홀로든 다중물리 문서의 3D 사슬에서든, 그리고 `mechanics.transient_thermoelastic3d`가, 모서리나 꼭짓점으로만 닿은 물체를 이제 경고합니다(`W-CONTACT-WITHOUT-AREA`). 그런 접촉에는 넓이가 없는데 선형 요소는 열을 흘려 보냅니다. 복사로만 식는 덩어리가 671 K 대신 1.6 K 상승으로 나와도 아무 말이 없었습니다. 그런 접촉이 있으면 접촉을 끊고 한 번 더 풀어 온도가 얼마여야 하는지 말합니다. 답은 그대로이고, 그런 접촉이 없는 모델은 다시 풀지 않습니다. `joule.steady3d`, `joule.transient3d`, 홀로 푸는 `mechanics.thermoelastic3d`의 열, `thermal.conjugate3d`, 2D 열 문서는 검사하지 않습니다. [모서리나 꼭짓점으로만 닿은 물체](packages/simcase/thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)를 보십시오.
