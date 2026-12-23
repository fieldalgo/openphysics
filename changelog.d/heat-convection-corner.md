# Added

## English

- `simcase`: **`W-CONVECTION-CORNER` warns when coarse elements let out too much heat where convection meets a fixed temperature**, in the 2D and 3D heat, Joule, thermoelectric, conjugate, buoyant, thermoelastic and induction heating kinds. The heat rate was wrong without a word: about 35 % too high for a 40 × 20 mm sheet of insulation at 200 W/(m² K) with 2 mm elements. The warning gives the estimated excess and the element length at the corner that brings it below 5 % of the convective heat rate. Results do not change, and no shipped example warns. In 3D on very coarse meshes the estimate can be low, and an error of 8.6 % gave no warning. [Convection beside a fixed temperature](docs/packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature).

## 한국어

- `simcase`: **대류 경계가 고정 온도와 만나는 곳에서 거친 요소가 열을 너무 많이 내보내면 `W-CONVECTION-CORNER`가 경고합니다.** 2D와 3D의 열, 줄 발열, 열전, 복합 열전달, 부력 유동, 열탄성, 유도 가열 종류에 붙습니다. 지금까지는 열량이 말없이 틀렸습니다. 40 × 20 mm 단열재, 200 W/(m² K), 2 mm 요소에서 약 35 % 컸습니다. 경고는 어림한 초과열과, 그것을 대류 열량의 5 % 아래로 내리는 모서리의 요소 길이를 적습니다. 결과는 바뀌지 않으며, 경고가 뜨는 배포 예제는 없습니다. 아주 거친 3D 메시에서는 어림이 작을 수 있고, 오차 8.6 %에서 경고하지 않은 경우가 있습니다. [고정 온도 옆의 대류](packages/simcase/thermal_regions2d.md#고정-온도-옆의-대류).
