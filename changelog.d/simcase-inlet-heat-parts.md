# Fixed

## English

- `simcase` `thermal.conjugate2d`, `thermal.conjugate3d` and `thermal.buoyant2d`: **`W-INLET-CONDUCTION` judges the heat through the solid and the heat through the fluid apart.** An inlet that also held a solid was compared with the 1 % of the solid only, so up to 28 % of the heat went upstream through the fluid without a word. The heat it names for the solid is that of the solid alone. Results do not change. A transient run still counts both as the solid's. [Inlets](docs/packages/simcase/conjugate_heat.md#inlets).

## 한국어

- `simcase` `thermal.conjugate2d`, `thermal.conjugate3d`, `thermal.buoyant2d`: **`W-INLET-CONDUCTION`이 고체로 가는 열과 유체로 가는 열을 따로 판정합니다.** 고체도 함께 붙잡은 입구는 고체의 1 %와만 견주어, 28 %까지의 열이 유체를 거슬러 말없이 나갔습니다. 고체의 열이라고 말하는 값은 이제 고체만의 것입니다. 결과는 바뀌지 않습니다. 과도 실행은 여전히 둘을 합쳐 고체의 것으로 칩니다. [입구](packages/simcase/conjugate_heat.md#입구).
