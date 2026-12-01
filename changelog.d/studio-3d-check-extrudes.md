# Fixed

## English

- `simcase` Studio: **the 3D builder's check, display and section take extrudes.** Since a 3d component takes rect, trapezoid and polygon extrudes, `POST /api/model3d/check` answered 500 (`KeyError: 'z0'`) for any component holding one, and the display and section answered 500 for a trapezoid or polygon extrude with sloped sides. Each feature's volume inside the domain is now its footprint clipped to the domain times its clipped z extent, exact for boxes, slab layers and the three profiles; "covered by" lists a later feature only where the two shapes share volume (a box in the notch of an L-shaped extrude covers nothing). A sloped side is drawn as its two triangles with `axis` and `at` null, a horizontal face with sloped edges as exact trapezoids, and the section cuts both exactly. A test walks every feature type and extrude profile the document takes, alone and beside a box, and asserts the check answers. [3D view, what it sends and answers](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 빌더의 검사, 표시, 단면이 extrude를 받습니다.** 3d 구성 요소가 rect, trapezoid, polygon extrude를 받게 된 뒤로 `POST /api/model3d/check`는 이를 가진 구성 요소에 500(`KeyError: 'z0'`)으로 답했고, 표시와 단면은 기운 옆면이 있는 trapezoid나 polygon extrude에 500으로 답했습니다. 이제 기능마다 영역 안 부피는 영역으로 자른 바닥 모양에 자른 z 길이를 곱한 값이며, 상자, 슬래브 층, 세 단면 모두 정확합니다. "covered by"는 두 모양이 부피를 함께 차지할 때만 뒤쪽 기능을 적습니다(L자 extrude의 오목한 곳에 놓인 상자는 아무것도 덮지 않습니다). 기운 옆면은 `axis`와 `at`이 null인 삼각형 두 개로, 기운 모서리가 있는 수평 면은 정확한 사다리꼴로 그리며, 단면은 둘 다 정확히 자릅니다. 문서가 받는 모든 기능 종류와 extrude 단면을 혼자, 그리고 상자 옆에 두고 검사가 답하는지 확인하는 테스트를 더했습니다. [3D 보기, 보내는 것과 응답](packages/simcase/studio_3d.md#보내는-것과-응답).
