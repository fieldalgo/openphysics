# Added

## English

- Studio: **CAD materials from the physmat library, with source and temperature.** In the CAD materials panel, **From the library** fills a new material's name and thermal conductivity from physmat. It also lists the density, specific heat, electrical conductivity and elastic values that are added with them, each with its source and the temperature it stands for. A temperature law (Hust and Lankford for Al and Cu) is evaluated at the temperature you give. Only what physmat holds is offered: missing properties are named and left unset. Materials without a physmat thermal conductivity, air among them, are listed as not offered. The new route `GET /api/model3d/cad/materials` gives the same list.

## 한국어

- Studio: **physmat 라이브러리의 CAD 재료를 출처와 온도와 함께 고를 수 있습니다.** CAD 재료 패널의 **라이브러리에서**는 physmat에서 새 재료의 이름과 열전도율을 채웁니다. 함께 넣는 밀도, 비열, 전기 전도율, 탄성 값도 각각의 출처, 그리고 그 값이 가리키는 온도와 함께 보여 줍니다. 온도 식(Al과 Cu는 Hust와 Lankford)은 입력한 온도에서 계산합니다. physmat에 있는 것만 씁니다. 없는 성질은 이름을 알려 주고 비워 둡니다. physmat에 열전도율이 없는 재료는 고를 수 없는 재료로 따로 보여 주며, 공기도 그렇습니다. 새 경로 `GET /api/model3d/cad/materials`가 같은 목록을 돌려줍니다.
