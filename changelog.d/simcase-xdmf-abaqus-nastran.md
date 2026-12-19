# Added

## English

- `simcase`: **XDMF export and Abaqus and Nastran meshes.** `simcase.export.export_xdmf` and `export_cad_xdmf` write a saved result or a Studio CAD record to one XDMF 3 file (every stored time, study point or saved time as a step; the arrays, names and unit block of the VTU export) with the data inline as XML through meshio's time-series writer, so no h5py and no new dependency. `simcase.mesh_formats` writes and reads a `meshine.TetMesh` as an Abaqus input file (`C3D4`, an `*ELSET` per region, an `*NSET` and `*SURFACE` per boundary tag; coordinates exact) or Nastran bulk data (`GRID*`, `CTETRA`, `CTRIA3` faces, names in comments; at most 5e-9 relative coordinate error, then byte-stable), with the standard library and NumPy only. Registered before the code: round trips equal in nodes, cells and tags, meshio 5.3 as the independent reader, foreign-file variants, refusals by name, no h5py, and the base install without meshio; nine injected errors are each caught. [XDMF and Abaqus and Nastran meshes](docs/packages/simcase/overview.md#xdmf-and-abaqus-and-nastran-meshes).

## 한국어

- `simcase`: **XDMF 내보내기와 Abaqus·Nastran 메시.** `simcase.export.export_xdmf`와 `export_cad_xdmf`는 저장된 결과나 Studio CAD 기록을 XDMF 3 파일 하나로 씁니다(저장 시각·study 지점마다 한 단계; VTU 내보내기의 배열·이름·단위 블록). 데이터는 meshio 시계열 writer로 인라인 XML에 쓰므로 h5py도 새 의존도 필요 없습니다. `simcase.mesh_formats`는 `meshine.TetMesh`를 Abaqus 입력 파일(`C3D4`, 영역마다 `*ELSET`, 경계 태그마다 `*NSET`·`*SURFACE`; 좌표 정확)이나 Nastran bulk data(`GRID*`, `CTETRA`, `CTRIA3` 면, 주석의 이름; 좌표 상대 오차 5e-9 이하, 그 뒤로 바이트 불변)로 표준 라이브러리와 NumPy만으로 쓰고 읽습니다. 코드 전에 등록한 기준: 왕복에서 절점·셀·태그 일치, 독립 판독기 meshio 5.3, 다른 프로그램식 파일, 이름을 밝힌 거절, h5py 없음, meshio 없는 기본 설치. 주입한 오류 아홉 개를 모두 잡습니다. [XDMF와 Abaqus·Nastran 메시](packages/simcase/overview.md#xdmf와-abaqusnastran-메시).
