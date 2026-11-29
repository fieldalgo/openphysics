# Fixed

## English

- `simcase` Studio: **a 3D run's physics type that is not a string is named as JSON.** A document whose one physics entry has `"type": 5`, `true` or `[1, "a"]` was refused as "Studio's 3D run does not take True documents yet" or "[1, 'a'] documents", in Python's spelling. It is now refused with `E-CONTRACT` as "Studio's 3D run takes a physics type written as a name in quotes; this entry's type is true. It takes thermal.steady3d.", the type written as JSON and cut to 40 characters. The words for a document with no physics entry are unchanged and are now built from the run-kind table, like the others. Check R0-4. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **문자열이 아닌 3D 실행의 물리 type은 JSON으로 이름을 댑니다.** 물리 항목 하나가 `"type": 5`, `true`, `[1, "a"]`인 문서는 "Studio's 3D run does not take True documents yet"이나 "[1, 'a'] documents"처럼 Python의 표기로 거부되었습니다. 이제 `E-CONTRACT`로 "Studio's 3D run takes a physics type written as a name in quotes; this entry's type is true. It takes thermal.steady3d."라고 거부하며, type은 JSON으로 40자까지 씁니다. 물리 항목이 없는 문서의 문구는 그대로이고, 이제 다른 문구처럼 실행 종류 표에서 만듭니다. 확인 R0-4. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
