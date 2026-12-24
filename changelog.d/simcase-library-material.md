# Added

## English

- `simcase`: **`simcase material physmat:<name> --for <physics type>` prints a library material as a `materials` entry**, with the properties that physics reads, their units and the source of each; `--into` adds it to a copy of a document. A property the record lacks is named and refused. Values over temperature or wavelength, or along one direction, need `--temperature`, `--wavelength` or `--direction`. The MCP tool `simcase_material` takes the same. [Guide](docs/modeling/materials.md#put-a-library-material-into-a-document).

## 한국어

- `simcase`: **`simcase material physmat:<이름> --for <물리 종류>`가 라이브러리 재료를 `materials` 항목으로 출력합니다.** 그 물리가 읽는 물성을 단위, 출처와 함께 적으며, `--into`를 주면 문서 사본에 넣습니다. 레코드에 없는 물성은 이름을 밝히고 거부합니다. 온도나 파장에 따른 값, 한 방향의 값에는 `--temperature`, `--wavelength`, `--direction`이 필요합니다. MCP 도구 `simcase_material`도 같은 인수를 받습니다. [안내](modeling/materials.md#라이브러리-재료를-문서에-넣기).
