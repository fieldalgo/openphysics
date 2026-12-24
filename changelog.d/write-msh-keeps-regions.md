# Fixed

## English

- `galerkin`: **`write_msh` keeps the regions and interfaces of a tetrahedral mesh.** It wrote every tetrahedron of a `Mesh3D` into one volume `domain` without a word, so a mesh of several materials came back as one material. Each region is now a volume of its name and each interface a surface of its name; `read_msh` gives them back. Write such files again. The file of a mesh without regions, or with the one region `domain`, is the same byte for byte; one region of another name now keeps it. A region without cells and interface faces that do not lie between their two regions are refused, and second-order meshes and hexahedra are refused by name instead of by an `AttributeError` ([mesh format](docs/packages/galerkin/mesh3d_format.md#producers)).

## 한국어

- `galerkin`: **`write_msh`가 사면체 메시의 영역과 경계면을 지킵니다.** `Mesh3D`의 모든 사면체를 말없이 부피 `domain` 하나로 써서, 재료가 여럿인 메시가 재료 하나로 돌아왔습니다. 이제 영역마다 그 이름의 부피를, 경계면마다 그 이름의 면을 쓰고 `read_msh`가 되돌려 줍니다. 그런 파일은 다시 쓰십시오. 영역이 없거나 `domain` 하나인 메시의 파일은 바이트까지 같고, 다른 이름의 영역 하나는 이제 이름을 지킵니다. 요소가 없는 영역과, 두 영역 사이에 있지 않은 경계면은 거부합니다. 2차 메시와 육면체는 `AttributeError` 대신 이름을 대고 거부합니다([메시 형식](packages/galerkin/mesh3d_format.md#생산자)).
