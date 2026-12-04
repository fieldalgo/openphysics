# Fixed

## English

- `meshine`: **`extrude` refuses a `materials` row for a region the footprint does not have.** Such a row was checked for its length and then ignored, so a region left out of the `Domain` (or a misspelt duplicate key next to the right one) gave a mesh without that region's material and no error. A mapping now needs exactly one row per footprint region; an extra row raises `ValueError` naming the extra keys and the footprint's regions. A missing row keeps its earlier message, which comes first. Functions and `None` are unchanged. [meshine](docs/packages/meshine/overview.md#layered-tetrahedral-meshes)

## 한국어

- `meshine`: **`extrude`가 바닥 메시에 없는 영역의 `materials` 행을 거부합니다.** 그런 행은 길이만 검사하고 무시했으므로, `Domain`에서 빠뜨린 영역(또는 맞는 키 옆의 철자가 틀린 키)이 있어도 그 영역의 재료가 없는 메시가 오류 없이 나왔습니다. 이제 매핑은 바닥 메시 영역마다 정확히 한 행을 가져야 하며, 여분 행은 여분 키와 바닥 메시 영역을 밝힌 `ValueError`입니다. 빠진 행은 전과 같은 메시지이며 먼저 검사합니다. 함수와 `None`은 그대로입니다. [meshine](packages/meshine/overview.md#적층-사면체-메시)
