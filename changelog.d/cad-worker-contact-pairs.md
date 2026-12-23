# Added

## English

- CAD worker: **on request a meshing replay says which two faces each contact triangle lies on, and how large each such pair is.** `--contact-pairs` beside `--plc` adds `pair_areas_mm2` to each contact and `facet_pairs` to the surface mesh. A contact between two bodies has one tag for all its faces, so without this a study cannot tell which part of a face another body covers. A piece whose pair cannot be told is refused (`CAD_MESH_UNSUPPORTED`, `contact`, with the face), not guessed. Without the option replies are the same to the byte.

## 한국어

- CAD 작업기: **요청하면 메시용 재생이 접촉 삼각형마다 어느 두 면 위에 있는지, 그런 짝마다 넓이가 얼마인지 알려 줍니다.** `--plc`와 함께 쓰는 `--contact-pairs`가 접촉마다 `pair_areas_mm2`를, 표면 메시에 `facet_pairs`를 더합니다. 두 바디의 접촉은 모든 면에 태그가 하나라서, 이것이 없으면 해석이 면의 어느 부분을 다른 바디가 덮는지 알 수 없습니다. 짝을 알 수 없는 조각은 짐작하지 않고 거부합니다(`CAD_MESH_UNSUPPORTED`, `contact`, 그 면과 함께). 이 옵션이 없으면 응답은 바이트까지 같습니다.
