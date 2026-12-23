# Added

## English

- `simcase`: **every example document of the repository comes with the installed package, and `python -m simcase example --list` lists them** with their physics types, a description and a mark on those that need meshloom. 76 examples, such as linear buckling, acoustics, porous flow, electrochemistry and rotating machines, were in the repository only. An unknown name now suggests the nearest ones. `-o model.json` writes the example as UTF-8: `>` in Windows PowerShell 5.1 writes UTF-16, and `validate` and `run` ended in a traceback on such a file; they now refuse it with `E-JSON` and say to save it as UTF-8. The wheel grows by 36 kB (0.8 %). [Supported documents](docs/packages/simcase/overview.md#supported-documents).

## 한국어

- `simcase`: **저장소의 모든 예제 문서가 설치본에도 들어가고, `python -m simcase example --list`가 물리 유형, 설명, meshloom이 필요한지와 함께 보여 줍니다.** 선형 좌굴, 음향, 다공성 유동, 전기화학, 회전 기기 등 예제 76개는 저장소에만 있었습니다. 없는 이름을 적으면 가까운 이름을 알려 줍니다. `-o model.json`은 예제를 UTF-8 파일로 씁니다. Windows PowerShell 5.1의 `>`는 UTF-16으로 쓰는데, 그런 파일에서 `validate`와 `run`이 오류 추적을 내며 끝났습니다. 이제 `E-JSON`으로 거부하고 UTF-8로 저장하라고 알려 줍니다. 휠은 36 kB(0.8 %) 커집니다. [지원 문서](packages/simcase/overview.md).
