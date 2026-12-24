# Added

## English

- `galerkin`: **The thermal entry length of liquid-metal ducts.** `galerkin.duct_heat.solve_duct_heat_entry` follows the temperature of a developed flow downstream from the inlet, with heating that may change along the duct and walls of given temperature: wall and bulk temperature, local Nusselt numbers and the length after which the temperature is developed. Conduction along the duct is left out; `AxialConductionWarning` names a Péclet number below 50 and jumps of the heating, and the page says how much it is. `HeatingSamplingWarning` names an interval in which the steps missed a part of a heating given as a callback. A flow that runs backward somewhere is refused. Registered before the code: Nusselt numbers within 2.2e-4 of a separate modal solution of our own between plates (Hartmann number 0 to 100); one of two parts of the conduction check, and the size that the sampling warning gives for a very short pulse, are recorded as registered, not met. [Heat in liquid-metal flow](docs/packages/galerkin/duct_heat.md#from-the-inlet-on).

## 한국어

- `galerkin`: **액체금속 관로의 열 입구 길이.** `galerkin.duct_heat.solve_duct_heat_entry`는 발달한 유동의 온도를 입구에서 하류로 따라갑니다. 가열은 관로를 따라 변할 수 있고 벽의 온도를 지정할 수도 있습니다. 벽 온도와 혼합 평균 온도, 국소 Nusselt 수, 온도가 발달하기까지의 길이를 줍니다. 관로를 따른 열전도는 뺐으며, `AxialConductionWarning`이 50보다 작은 Péclet 수와 가열이 뛰는 곳을 알리고 그 크기는 문서에 있습니다. `HeatingSamplingWarning`은 콜백으로 준 가열의 일부를 단계가 놓친 간격을 알립니다. 어딘가에서 거꾸로 흐르는 유동은 거부합니다. 코드를 쓰기 전에 등록했습니다: 평판 사이의 Nusselt 수가 따로 만든 자체 모드 풀이와 2.2e-4 안에서 맞습니다(Hartmann 수 0~100). 열전도 점검의 두 부분 중 하나와, 아주 짧은 펄스에서 경고가 말하는 크기는 등록 기준 미충족으로 기록했습니다. [액체금속 유동의 열](packages/galerkin/duct_heat.md#입구에서부터).
