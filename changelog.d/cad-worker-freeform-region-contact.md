# Changed

## English

- CAD worker: **a part with free-form faces inside an enclosure or cavity meshes.** A contact on a free-form surface is meshed when it lies between a region body (contract version 16 section 6) and a body it was cut from, since the two faces are one surface made by one kernel operation; two independent free-form faces in contact stay refused (`CAD_MESH_UNSUPPORTED` `contact`). Such a mesh is allowed 16 settle rounds instead of 8, which an imported half cylinder in a box needs at h 0.5 (12); every other mesh is unchanged.

## 한국어

- CAD 작업기: **자유 곡면이 있는 부품을 enclosure나 cavity 안에서 메시합니다.** 자유 곡면 위의 접촉은 영역 바디(계약 버전 16 6절)와 그것을 잘라 낸 바디 사이일 때 메시합니다. 두 면이 한 커널 연산이 만든 같은 곡면이기 때문입니다. 서로 독립인 두 자유 곡면의 접촉은 그대로 거부합니다(`CAD_MESH_UNSUPPORTED` `contact`). 이런 메시는 settle 라운드를 8 대신 16까지 쓸 수 있으며, 상자 안의 가져온 반원기둥은 h 0.5에서 12라운드가 듭니다. 다른 메시는 바뀌지 않습니다.
