# Added

## English

- `simcase`: thermoelectric documents take `contact`: an electrical and a thermal contact resistance on the interface of two regions, with the temperature on each side, the current and the Joule heat in the summary. `simcase.split_regions` gives the two sides of an interface their own nodes just before the solve; the mesh and the other bonds stay. One example. [Contact resistance](docs/packages/simcase/thermoelectric3d.md#contact-resistance).

## 한국어

- `simcase`: 열전 문서가 `contact`를 받습니다. 두 영역의 경계에 전기·열 접촉 저항을 두며, 요약에 양쪽 온도, 전류, 줄열을 적습니다. `simcase.split_regions`가 풀이 직전에 경계 양쪽에 절점을 따로 주고, 메시와 다른 결합은 그대로 둡니다. 예제는 하나입니다. [접촉 저항](packages/simcase/thermoelectric3d.md#접촉-저항).
