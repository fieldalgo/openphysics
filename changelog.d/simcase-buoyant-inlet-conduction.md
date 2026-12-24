# Added

## English

- `simcase`: **`thermal.buoyant2d` warns when an inlet takes heat out of a solid it touches.** `W-INLET-CONDUCTION`, new in the conjugate kinds, now also comes here, where the inlet still holds the points it shares with a solid: over a copper plate heated by 200 W/m, 161 W/m left through the inlet without a word. Results do not change. In all three kinds the warning now also comes when the heat goes upstream through the fluid of an inlet that touches a solid: up to 29 % went that way without a word. The heat it names for the solid is that of the solid alone. The transient kind does not warn yet. [Limits](docs/packages/simcase/buoyant_flow.md#limits).

## 한국어

- `simcase`: **`thermal.buoyant2d`가 입구가 맞닿은 고체의 열을 빼낼 때 경고합니다.** 공액 종류의 새 경고 `W-INLET-CONDUCTION`이 이제 여기서도 나옵니다. 이 종류의 입구는 고체와 공유하는 점을 여전히 붙잡으며, 200 W/m로 가열한 구리판에서 161 W/m가 말없이 입구로 나갔습니다. 결과는 바뀌지 않습니다. 세 종류 모두, 고체에 닿은 입구의 유체를 거슬러 열이 나갈 때도 이제 경고합니다. 전에는 29 %까지 말없이 나갔습니다. 고체로 나간다고 말하는 열은 고체만의 값입니다. 과도 종류는 아직 경고하지 않습니다. [한계](packages/simcase/buoyant_flow.md#한계).
