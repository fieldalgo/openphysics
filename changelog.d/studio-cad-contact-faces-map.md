# Added

## English

- Studio CAD: **the contact pressure is drawn on the touching faces (version 17).** A record that keeps `surface.contact_faces` draws, under **Contact pressure**, the first body's side of each pair opaque and coloured from 0 to the record's largest contact pressure, over the rest of the model drawn see-through in grey, on the deformed shape; a **Pair** choice draws all pairs or one pair alone, framed; a pair whose first body is unticked under **Bodies shown** is not drawn. The reader checks the faces (the pairs of `values.contacts` in their order, whole triangles, pressures from 0 to the largest) and takes a record without them as before. [Studio workspace guide](docs/packages/simcase/workspace.md#frictionless-contact-version-17).

## 한국어

- Studio CAD: **접촉 압력을 맞닿은 면 위에 그립니다(버전 17).** `surface.contact_faces`를 지닌 기록은 **접촉 압력**에서 각 쌍의 첫 바디 쪽을 불투명하게 0부터 기록의 최대 접촉 압력까지 칠하고, 모델의 나머지는 회색으로 비쳐 보이게 변형된 형상 위에 그립니다. **쌍** 선택은 모든 쌍이나 한 쌍만 맞춰 그리며, **보이는 바디**에서 첫 바디를 끈 쌍은 그리지 않습니다. 읽기는 그 면을 확인하고(`values.contacts`의 쌍과 그 순서, 온전한 삼각형, 0부터 최댓값까지의 압력), 그 면이 없는 기록은 전처럼 받습니다. [Studio 작업 공간 안내](packages/simcase/workspace.md#마찰-없는-접촉버전-17).
