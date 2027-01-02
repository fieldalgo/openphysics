# Added

## English

- simcase: `electric.steady2d`, `joule.steady2d`, `electric.steady3d` and `joule.steady3d`, alone and in the chains and loops of a multiphysics document, now warn when the mesh is too coarse for the current (`W-CURRENT-RESOLUTION`): at a corner, a narrow neck or the end of a terminal. The message gives the estimated error of the resistance, the place and the element size to use. The answers are unchanged. See [a mesh too coarse for the current](docs/packages/simcase/electric_steady3d.md#a-mesh-too-coarse-for-the-current).

## 한국어

- simcase: `electric.steady2d`, `joule.steady2d`, `electric.steady3d`, `joule.steady3d`가 단독으로든 다중물리 문서의 사슬과 반복에서든, 메시가 전류에 비해 거칠면 이제 경고합니다(`W-CURRENT-RESOLUTION`). 모서리, 좁은 목, 단자 끝에서 그렇습니다. 경고문이 저항의 어림한 오차, 자리, 쓸 요소 크기를 말합니다. 답은 바뀌지 않습니다. [전류에 비해 거친 메시](packages/simcase/electric_steady3d.md#전류에-비해-거친-메시)를 보십시오.
