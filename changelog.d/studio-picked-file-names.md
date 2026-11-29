# Fixed

## English

- Studio: a file chosen in the browser's save picker or opened with File › Open keeps its name when the name has non-ASCII letters or common punctuation, such as `설계.json`, `Prüfung.json`, `a+b.json` or `run#2.json`. Before, such a name was forgotten: the header said the work was not saved to a file, Save opened the picker or name dialog again, the next Save suggested `untitled-project.json`, and browser recovery lost the link to the file. Names with a path separator, a control character or one of `< > : " | ? *` are still not kept. Names typed in Studio's own Save name dialog still keep only letters A–Z, digits, spaces and `. _ - ( )`. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: 브라우저의 저장 선택 창에서 고르거나 File › Open으로 연 파일은 `설계.json`, `Prüfung.json`, `a+b.json`, `run#2.json`처럼 이름에 ASCII가 아닌 글자나 흔한 문장 부호가 있어도 이름을 기억합니다. 이전에는 이런 이름을 잊어서, 머리글에 파일로 저장되지 않았다고 나오고, Save가 선택 창이나 이름 대화 상자를 다시 열고, 다음 Save가 `untitled-project.json`을 제안했으며, 브라우저 복구가 파일과의 연결을 잃었습니다. 경로 구분자, 제어 문자, `< > : " | ? *` 중 하나가 든 이름은 여전히 기억하지 않습니다. Studio 자체의 Save 이름 대화 상자에 입력하는 이름은 지금처럼 A–Z 글자, 숫자, 공백, `. _ - ( )`만 남깁니다. [작업 공간](packages/simcase/workspace.md).
