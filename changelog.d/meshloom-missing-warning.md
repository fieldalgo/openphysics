# Changed

## English

- `simcase`: **`validate` warns when a 3D document needs meshloom and it is not installed** (`W-MESHER-MISSING`, new in `physmat`'s diagnostic registry), instead of passing silently a document that `run` refuses. The exit code stays 0, and 3 under `--strict` as for any warning. For a plain box, the warning and `run`'s refusal also give the `layers` feature that needs no meshloom and say how its side names change. [Diagnostics](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **3D 문서에 meshloom이 필요한데 설치되어 있지 않으면 `validate`가 경고합니다**(`W-MESHER-MISSING`, `physmat` 진단 등록부에 추가). 전에는 `run`이 거부할 문서를 말없이 통과시켰습니다. 종료 코드는 0 그대로이고, `--strict`에서는 다른 경고처럼 3입니다. 단순한 상자라면 경고와 `run`의 거부 문구가 meshloom 없이 되는 `layers` 피처와 옆면 이름이 어떻게 바뀌는지도 알려 줍니다. [진단](packages/simcase/document_format.md).
