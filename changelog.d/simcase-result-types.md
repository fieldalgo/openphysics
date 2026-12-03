# Added

## English

- `simcase`: **`simcase.result_types(document)` says what `simcase.run` would return for a document.** It gives the result types the document's physics kind declares, for example `(simcase.RunResult,)` for `em.modes2d`. It takes a `Document` or a raw tree; a tree no kind claims raises the reader's own refusal. A consumer such as Studio asks it instead of reaching into the physics registry. [Documentation](docs/packages/simcase/providers.md#listing-the-providers).

## 한국어

- `simcase`: **`simcase.result_types(document)`는 문서에 대해 `simcase.run`이 무엇을 돌려줄지 알려 줍니다.** 문서의 물리 종류가 선언한 결과 형식을 돌려줍니다. 예를 들어 `em.modes2d`는 `(simcase.RunResult,)`입니다. `Document`나 원시 트리를 받으며, 어떤 종류도 맡지 않는 트리는 읽기 자신의 거부를 냅니다. Studio 같은 사용자는 물리 registry를 직접 들여다보는 대신 이것을 묻습니다. [문서](packages/simcase/providers.md#공급자-목록).
