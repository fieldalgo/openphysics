# Fixed

## English

- Studio: **`/api/multiphysics/validate` answers a physics `type` that is not a name with the reader's diagnostics.** A list or an object there answered 500 *Studio failed unexpectedly*, because Studio's run check gathered the types in a set. It now leaves such a type to the reader, whose diagnostic names it at its path, and the route answers its usual refusal, `{"ok": false, "diagnostics": [...]}`. A physics entry without a type no longer adds *… also has None* to the run refusal.

## 한국어

- Studio: **`/api/multiphysics/validate`가 이름이 아닌 물리 `type`을 읽기의 진단으로 답합니다.** 그 자리에 목록이나 객체가 오면 Studio의 실행 확인이 유형을 집합에 모았기 때문에 500 *Studio failed unexpectedly*를 답했습니다. 이제 그런 유형은 읽기에 맡겨 그 진단이 경로와 함께 이름을 대고, 경로는 평소의 거부 `{"ok": false, "diagnostics": [...]}`를 답합니다. 유형이 없는 물리 항목은 더는 실행 거부에 *… also has None*을 덧붙이지 않습니다.
