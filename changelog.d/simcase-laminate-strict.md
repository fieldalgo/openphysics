# Changed

## English

- `simcase`: **`run --strict` stops on the warnings that a laminate document raises after its solve.** They passed unseen. A `ply_discount` study, for example, always warns that its ultimate load depends on the mesh, so with `--strict` it now needs `"accept": {"W-ULTIMATE-LOAD-MESH": "<your reason>"}` in its physics entry. The results are written either way. [Laminates](docs/packages/simcase/mechanics_laminate.md).

## 한국어

- `simcase`: **적층 문서가 푼 뒤에 내는 경고에서 `run --strict`가 멈춥니다.** 전에는 그냥 지나갔습니다. 예를 들어 `ply_discount` 해석은 최종 하중이 메시에 따라 달라진다고 언제나 경고하므로, `--strict`에서는 물리 항목에 `"accept": {"W-ULTIMATE-LOAD-MESH": "<까닭>"}`이 있어야 합니다. 어느 쪽이든 결과는 저장됩니다. [적층](packages/simcase/mechanics_laminate.md).
