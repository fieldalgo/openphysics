# Changed

## English

- `simcase`: **Studio reads the new CAD result names of version 13 and the earlier ones alike.** The rates of fixed-temperature faces and electrodes now come from the assembled residual, so the records that hold them take new names: `cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`, `cad-joule-v2`, `cad-structural-v2` and `cad-sweep-v2`. Studio's record readers take both these and the earlier names (`-v3`, `-v1`) in the same shape. A record of an earlier name is summarized and compared as one of its new name. `cadResultName` gives a record's current name. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio가 버전 13의 새 CAD 결과 이름과 앞선 이름을 똑같이 읽습니다.** 고정 온도 면과 전극의 열량·전류를 이제 조립 잔차에서 얻으므로, 그 값을 담는 기록은 새 이름을 씁니다: `cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`, `cad-joule-v2`, `cad-structural-v2`, `cad-sweep-v2`. Studio의 기록 읽개는 이 이름들과 같은 꼴의 앞선 이름(`-v3`, `-v1`)을 모두 받습니다. 앞선 이름의 기록은 새 이름의 기록처럼 요약하고 비교합니다. `cadResultName`은 기록의 현재 이름을 줍니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
