# Added

## English

- `simcase`: **`results.mesh_check` for 2D region documents, and for the largest stress and heat flux.** Region documents of steady heat, elasticity and thermoelasticity are solved again with every triangle split in four, new nodes on their circles and arcs. The check lists the points of the document where the exact stress or heat flux has no upper limit (sharp corners, ends of supports, corners of material interfaces, crack tips), with the exponent of the field computed from the angles, materials and conditions there. A peak that grows at such a point gets `W-PEAK-UNBOUNDED`: no finer mesh settles it. A peak elsewhere is judged by its change, and the message gives the element size for the feature at the peak. Off by default, and the results are the same bits with and without it; axisymmetric components and `enclosure_radiation` refuse the key by name. [Is the mesh fine enough?](docs/packages/simcase/mesh_check.md).

## 한국어

- `simcase`: **2D 영역 문서와 최대 응력·최대 열유속의 `results.mesh_check`.** 정상 열, 탄성, 열탄성의 영역 문서를 모든 삼각형을 넷으로 나누고 새 절점을 원과 호 위에 놓은 메시에서 다시 풉니다. 검사는 정확한 응력이나 열유속에 상한이 없는 점(날카로운 모서리, 지지의 끝, 재료 경계의 모서리, 균열 끝)의 목록을 만들고, 그곳의 각도와 재료와 조건에서 장의 지수를 계산합니다. 그런 점에서 커지는 최대값은 `W-PEAK-UNBOUNDED`를 받습니다. 메시를 곱게 해도 자리 잡지 않습니다. 다른 곳의 최대값은 변화로 판정하고, 최대값이 있는 도형에 줄 요소 크기를 알려 줍니다. 기본값은 꺼짐이고 켜든 끄든 결과는 비트까지 같습니다. 축대칭 부품과 `enclosure_radiation`은 키를 이름을 밝혀 거부합니다. [메시가 충분히 고운가?](packages/simcase/mesh_check.md).
