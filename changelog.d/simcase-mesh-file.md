# Added

## English

- `simcase`: **a mesh file as the geometry of a document.** `geometry.mesh_file` reads linear tetrahedra from a Gmsh, Abaqus, Nastran or Exodus II file beside the document, for `thermal.steady3d`, `mechanics.elasticity3d`, `mechanics.modes3d` and the two wheel types, whose sector may then have curved cuts and any axis. The file must lie below the document's folder, links are refused, and the result names its SHA-256. Bodies that overlap, or touch without common nodes, are refused. Not on Windows, not in Studio or the MCP server. [Mesh file](docs/packages/simcase/mesh_file.md).

## 한국어

- `simcase`: **메시 파일을 문서의 기하로 씁니다.** `geometry.mesh_file`이 문서 옆의 Gmsh, Abaqus, Nastran, Exodus II 파일에서 선형 사면체를 읽습니다. `thermal.steady3d`, `mechanics.elasticity3d`, `mechanics.modes3d`와 바퀴 두 종류에서 쓰며, 바퀴 조각은 절단면이 굽어도 되고 축도 아무 방향이나 됩니다. 파일은 문서 폴더 아래에 있어야 하고 링크는 거부하며, 결과에 SHA-256을 적습니다. 겹친 물체와, 절점을 함께 쓰지 않고 맞닿은 물체는 거부합니다. Windows, Studio, MCP 서버에서는 쓸 수 없습니다. [메시 파일](packages/simcase/mesh_file.md).
