# Changed

## English

- Studio CAD: a mesh plan finds each body's and each face's triangles from an index built once, instead of reading every facet again for each body. On 256 bodies the estimate before meshing takes 0.59 s instead of 0.90 s. Its value and the triangles are unchanged.

## 한국어

- Studio CAD: 메시 계획이 바디마다 모든 면을 다시 읽지 않고, 한 번 만든 색인에서 각 바디와 각 면의 삼각형을 찾습니다. 바디 256개에서 메싱 전 추정이 0.90 s에서 0.59 s로 줄었습니다. 추정값과 삼각형은 그대로입니다.
