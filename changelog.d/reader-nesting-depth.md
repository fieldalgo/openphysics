# Fixed

## English

- `simcase`: **the document reader refuses JSON nested more than 64 deep, so Studio no longer answers 500 for it.** A body nested 1000 deep was parsed, and the reader's clean-up pass then exceeded the interpreter's recursion limit. Studio answered 500, on the 2D routes in plain text: `/api/validate`, `/api/mesh`, `/api/run`, `/api/multiphysics/validate`, `/api/geometry-lab/evaluate`, `/api/materials/preview` and the 3D model routes. Nesting beyond 64 levels is now refused with `E-JSON` *the JSON nesting is too deep*, the reader's words for nesting too deep to parse, and Studio answers 400 with a JSON body. The deepest JSON file in the repository, shipped or tested, is 12 levels. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **문서 읽기가 64단계를 넘게 겹친 JSON을 거부하므로 Studio가 더는 500을 답하지 않습니다.** 1000단계로 겹친 본문은 해석된 뒤 읽기의 정리 과정이 인터프리터의 재귀 한도를 넘었습니다. Studio는 500을, 2D 경로에서는 일반 텍스트로 답했습니다(`/api/validate`, `/api/mesh`, `/api/run`, `/api/multiphysics/validate`, `/api/geometry-lab/evaluate`, `/api/materials/preview`, 3D 모델 경로). 이제 64단계를 넘는 겹침은 해석할 수 없을 만큼 깊은 겹침에 대한 읽기의 말 그대로 `E-JSON` *the JSON nesting is too deep*로 거부하고, Studio는 JSON 본문과 함께 400을 답합니다. 저장소의 JSON 파일 가운데 배포하거나 시험하는 것 중 가장 깊은 것은 12단계입니다. [문서 형식](packages/simcase/document_format.md).
