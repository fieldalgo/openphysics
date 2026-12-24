# Fixed

## English

- `galerkin`: **`write_msh` keeps the regions and interfaces of a tetrahedral mesh.** It wrote every tetrahedron of a `Mesh3D` into one volume `domain` without a word, so a mesh of several materials came back as one material. Each region is now a volume of its name and each interface a surface of its name; `read_msh` gives them back. Write such files again ([mesh format](docs/packages/galerkin/mesh3d_format.md#producers)).
  - The file is the same byte for byte for a planar mesh and for a `Mesh3D` without regions or with the one region `domain`. It changes for a `Mesh3D` with several regions, with interfaces, or with one region of another name, which is now kept.
  - Calls on a `Mesh3D` that are newly refused (`ValueError`, no file written): a region name without tetrahedra; a region name that a `.msh` file cannot keep (empty, with a double quote or a line break, over the length limit); `interfaces` without `regions`; interface faces that do not lie between their two regions; an interface with the name of another surface.
  - Second-order meshes and hexahedra, which stopped with an `AttributeError`, are refused by name (`TypeError`), and so is any object that is not a `galerkin.Mesh` or `Mesh3D`.

## 한국어

- `galerkin`: **`write_msh`가 사면체 메시의 영역과 경계면을 지킵니다.** `Mesh3D`의 모든 사면체를 말없이 부피 `domain` 하나로 써서, 재료가 여럿인 메시가 재료 하나로 돌아왔습니다. 이제 영역마다 그 이름의 부피를, 경계면마다 그 이름의 면을 쓰고 `read_msh`가 되돌려 줍니다. 그런 파일은 다시 쓰십시오([메시 형식](packages/galerkin/mesh3d_format.md#생산자)).
  - 평면 메시와, 영역이 없거나 `domain` 하나인 `Mesh3D`의 파일은 바이트까지 같습니다. 영역이 여럿이거나, 경계면이 있거나, 하나뿐인 영역의 이름이 `domain`이 아닌 `Mesh3D`의 파일은 달라집니다. 그 이름은 이제 지켜집니다.
  - `Mesh3D`에서 새로 거부하는 호출(`ValueError`, 파일을 쓰지 않음): 사면체가 없는 영역 이름, `.msh` 파일이 지킬 수 없는 영역 이름(빈 이름, 큰따옴표나 줄바꿈이 든 이름, 길이 한도를 넘는 이름), `regions` 없는 `interfaces`, 그 두 영역 사이에 있지 않은 경계면의 면, 다른 면과 이름이 같은 경계면.
  - `AttributeError`로 멈추던 2차 메시와 육면체는 이름을 대고 거부합니다(`TypeError`). `galerkin.Mesh`나 `Mesh3D`가 아닌 객체도 같습니다.
