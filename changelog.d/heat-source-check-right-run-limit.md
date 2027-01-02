# Changed

## English

- The pages of `thermal.steady3d` and `mechanics.thermoelastic3d` name a limit of the judging of the 3D heat checks: it looks at each region's highest and lowest temperature only, so it does not see an error inside a layer whose extremes lie on its faces. In one layer stack with one element through a heated layer, those extremes were within 0.17 % while the temperature inside the layer was 25 % of the span low (displacement 23 %, the layer's von Mises stress 42 % low), and `W-SOURCE-RESOLUTION` said so (a bend of 20.1 % of the span). The thermoelastic page also says that 35 runs with a wrong displacement or stress and a temperature judged right still get no warning, with a region's highest stress off by up to 71 %.

## 한국어

- `thermal.steady3d`와 `mechanics.thermoelastic3d` 문서가 3D 열 검사 판정의 한계를 적습니다. 판정은 영역마다 가장 높고 낮은 온도만 보므로, 그 온도가 층의 면에 놓이면 층 안의 오차를 보지 못합니다. 데운 층의 두께에 요소가 하나인 층 쌓기 하나에서 그 온도는 0.17 % 안이었지만 층 안의 온도는 폭의 25 % 낮았고(변위 23 %, 그 층의 von Mises 응력 42 % 낮음), `W-SOURCE-RESOLUTION`이 이를 말했습니다(폭의 20.1 % 휨). 열응력 문서는 또, 변위나 응력이 틀리고 온도가 맞다고 판정된 35건이 여전히 경고를 받지 않으며 영역의 가장 높은 응력이 많게는 71 % 틀렸다고 적습니다.
