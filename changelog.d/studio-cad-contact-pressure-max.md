# Fixed

## English

- Studio CAD: **a structural run whose largest contact pressure lies on a touching face inside the model opens (version 17).** The outer surface leaves out a face that touches another body, so the surface's own largest contact pressure can be below the record's `contact_pressure_max`; Studio refused such a record (a block between two walls, for one). It now checks `contact_pressure_max` against the largest pressure of the pairs and the surface's pressures as at most it. [Studio workspace guide](docs/packages/simcase/workspace.md#frictionless-contact-version-17).

## 한국어

- Studio CAD: **최대 접촉 압력이 모델 안쪽의 맞닿은 면에 있는 구조 실행이 열립니다(버전 17).** 바깥 표면은 다른 바디와 맞닿은 면을 빼므로 표면의 최대 접촉 압력이 기록의 `contact_pressure_max`보다 작을 수 있는데, Studio는 그런 기록(예: 두 벽 사이의 블록)을 거부했습니다. 이제 `contact_pressure_max`를 쌍들의 최대 압력과 맞춰 보고, 표면의 압력은 그 이하인지 봅니다. [Studio 작업 공간 안내](packages/simcase/workspace.md#마찰-없는-접촉버전-17).
