# Added

## English

- simcase: **export of Studio CAD run records**. `export.export_cad_record` writes a VTU with the record's temperature, electric potential, displacement, current density, von Mises stress and body regions, under physmat's quantity names with their units. `export.export_cad_time_series` writes a transient record's saved times as VTU files and a PVD. `export.write_cad_msh` writes the record's mesh as Gmsh MSH 4.1, with each body and exposed face as a named physical group, through `meshine.write_msh`. Each array reads back exactly with meshio and `gmshio.read_msh`.

## 한국어

- simcase: **Studio CAD 실행 기록 내보내기** 추가. `export.export_cad_record`는 기록의 온도, 전위, 변위, 전류 밀도, von Mises 응력, 바디 영역을 physmat 물리량 이름과 단위로 VTU에 씁니다. `export.export_cad_time_series`는 과도 기록의 저장 시각마다 VTU를 쓰고 PVD로 묶습니다. `export.write_cad_msh`는 기록의 메시를 바디와 노출 면을 이름 있는 physical group으로 하여 `meshine.write_msh`로 Gmsh MSH 4.1에 씁니다. 모든 배열은 meshio와 `gmshio.read_msh`로 정확히 다시 읽힙니다.
