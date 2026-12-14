# Fixed

## English

- Studio CAD: in an assembly, the CAD worker refuses before meshing a contact whose two faces lie farther apart than the PLC's merge distance, max(1e-9 of the largest body's box diagonal, 1e-9 mm), whether as a gap or a penetration. The refusal is `CAD_MESH_UNSUPPORTED` with reason `contact`, naming both bodies. Such a contact used to reach the mesher and fail there with `CAD_MESH_QUALITY`. [Docs](docs/packages/simcase/cad_document_v13.md#15-implementation-notes).

## 한국어

- Studio CAD: 조립체에서 접촉하는 두 면이 PLC 병합 거리 max(가장 큰 바디 bbox 대각선의 1e-9, 1e-9 mm)보다 떨어져 있으면, 틈이든 관입이든 CAD 작업기가 메시 전에 거부합니다. 거부는 `CAD_MESH_UNSUPPORTED`이고, 사유 `contact`와 두 바디를 밝힙니다. 전에는 이런 접촉이 메셔까지 가서 `CAD_MESH_QUALITY`로 실패했습니다. [문서](packages/simcase/cad_document_v13.md#15-구현-노트).
