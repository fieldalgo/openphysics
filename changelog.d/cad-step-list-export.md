# Added

## English

- Studio CAD: **the CAD worker lists the solids of a STEP file and exports a model as STEP.** Its `--step-list` request reads an AP203, AP214 or AP242 file and lists each solid with its placement in the assembly, its faces and its measures; its `--step-export` request writes the model's bodies as one AP242 file in millimetres, each face named by its reference, and the same model always gives the same bytes. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD: **CAD 작업기가 STEP 파일의 솔리드를 나열하고 모델을 STEP으로 내보냅니다.** `--step-list` 요청은 AP203, AP214, AP242 파일을 읽어 솔리드마다 어셈블리 안의 배치, 면, 측정값을 나열합니다. `--step-export` 요청은 모델의 바디를 밀리미터 단위 AP242 파일 하나로 쓰며, 면마다 참조를 이름으로 붙이고, 같은 모델은 언제나 같은 바이트를 줍니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
