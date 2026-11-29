# Fixed

## English

- `simcase`: **Studio's file readers refuse a key named `__proto__`, at its path, so a file cannot set the prototype of an object they build.** The compact map reader copied a multiphysics run's `result`, its `physics`, a `coupled` block and its `refractive_index` key by key. A `"__proto__"` key in any of them, in a file whose run records were re-digested after it was added, set the copied object's prototype to an object from the file. Object.prototype itself was never reached. The session, 3D model and project readers now refuse such a file first, with *Unknown key "\_\_proto\_\_" at runs[0].result in the session file.* (or *… in the project file.*). Files Studio writes hold no such key. [Documentation](docs/security.md#browser-studio).

## 한국어

- `simcase`: **Studio의 파일 읽기가 이름이 `__proto__`인 키를 경로와 함께 거부하므로, 파일이 읽는 쪽이 만드는 객체의 프로토타입을 정할 수 없습니다.** compact 맵 읽기는 다중물리 실행의 `result`, 그 `physics`, `coupled` 블록과 그 `refractive_index`를 키 하나씩 복사했습니다. 키를 넣은 뒤 실행 기록의 digest를 다시 계산한 파일에서, 이 중 어디든 `"__proto__"` 키가 있으면 복사한 객체의 프로토타입이 파일 속 객체가 되었습니다. Object.prototype 자체에는 닿지 않았습니다. 이제 세션, 3D 모델, 프로젝트 읽기는 이런 파일을 먼저 *Unknown key "\_\_proto\_\_" at runs[0].result in the session file.*(또는 *… in the project file.*)로 거부합니다. Studio가 쓰는 파일에는 이런 키가 없습니다. [문서](security.md#브라우저-studio).
