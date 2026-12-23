# Fixed

## English

- Studio: **an assembly's results can be seen, saved, opened and restored.** Studio's record readers refused every record of an assembly run ("Invalid heat result."). That covered steady and transient heat, electric, Joule heating, structural and thermo-structural studies at either element order, and sweeps. They now take the record's `instances`, the faces and contacts named with their instances, and each instance body's material from its part's entry, as version 13 section 10 gives them. A record whose `instances` does not match its document is still refused. A new test feeds every record kind the server writes, of a part document and of an assembly and at each element order, into Studio's readers. [Workspace](docs/packages/simcase/workspace.md#assemblies-version-13).

## 한국어

- Studio: **조립체의 결과를 보고, 저장하고, 열고, 복구할 수 있습니다.** Studio의 기록 판독기는 조립체 실행의 기록을 모두 거부했습니다("Invalid heat result."). 정상·과도 열전도, 전기, 줄 발열, 두 요소 차수의 구조·열-구조 스터디, 훑기가 모두 해당합니다. 이제 버전 13 10절대로 기록의 `instances`, 인스턴스로 이름한 면과 접촉, 부품 항목과 인스턴스 자기 항목에서 정해지는 인스턴스 바디의 재료를 받습니다. `instances`가 문서와 맞지 않는 기록은 여전히 거부합니다. 새 시험은 서버가 쓰는 모든 기록 종류를 부품 문서와 조립체, 각 요소 차수로 Studio 판독기에 넣어 봅니다. [작업 공간](packages/simcase/workspace.md#조립체버전-13).
