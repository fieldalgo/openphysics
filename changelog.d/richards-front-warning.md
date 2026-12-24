# Added

## English

- `simcase`: **a `flow.richards2d` run says how far off its infiltrated amount is because of the mesh.** Where a given head or water level lets water into dry soil, elements too high for the depth of the wet soil let too much in, by up to a third in our cases, and the water balance does not show it. Until now a run said only that the front is not judged. `W-RICHARDS-FRONT-RESOLUTION` gives the estimated error and an element height that suits, without a second solve. It also counts a head that rises or falls within the steps, which let up to half as much again in, and says how much shorter the steps should be, and a thin crust of few elements that the front has passed, or that it cannot tell there. For water from a given flux the info now says what a coarse mesh changes. [Is the wetting front resolved?](docs/packages/simcase/richards2d.md#diagnostics)

## 한국어

- `simcase`: **`flow.richards2d` 해석이 메시 때문에 침투량이 얼마나 틀렸는지 말합니다.** 주어진 수두나 수위로 마른 흙에 물이 들 때, 젖은 흙의 깊이에 비해 요소가 높으면 물이 너무 많이 들어갑니다. 저희 사례에서 최대 3분의 1이었고 물 수지에는 나타나지 않습니다. 지금까지는 전선을 판단하지 않는다고만 말했습니다. `W-RICHARDS-FRONT-RESOLUTION`이 다시 풀지 않고 어림한 오차와 맞는 요소 높이를 적습니다. 걸음 안에서 수두가 오르내리는 것도 셉니다. 그런 해석은 물을 절반까지 더 들이기도 했습니다. 걸음을 몇 배 짧게 할지도 적습니다. 전선이 이미 지나온, 요소가 몇 없는 얇은 겉층도 세고, 알 수 없으면 그렇다고 말합니다. 지정 유속으로 드는 물에는 성긴 메시가 무엇을 바꾸는지 말합니다. [젖음 전선을 메시가 담는가](packages/simcase/richards2d.md#진단)
