# 메시 파일을 문서의 기하로 쓰기 (`geometry.mesh_file`)

[English](../../../../../packages/simcase/mesh_file.md) | **한국어**

문서는 기하를 설명하는 대신 파일의 사면체 메시를 쓸 수 있습니다. Gmsh로 메시를 만든 CAD 물체, 날개가 비틀린 바퀴의 한 조각, 다른 프로그램에서 이미 쓴
메시 같은 것입니다. 파일은 문서 옆에 둡니다. 다섯 종류가 메시 파일을 읽습니다.

| 종류 | |
|---|---|
| [`thermal.steady3d`](thermal_steady3d.md) | 정상 열전도 |
| [`mechanics.elasticity3d`](mechanics_elasticity3d.md) | 정적 응력 |
| [`mechanics.modes3d`](mechanics_modes3d.md) | 고유진동수 |
| [`mechanics.cyclic_modes3d`, `mechanics.cyclic_elasticity3d`](mechanics_cyclic3d.md) | 한 조각으로 푸는 바퀴 |

다른 종류는 모두 이 블록을 이름을 밝혀 거부합니다. 그런 종류는 Python에서 메시를 읽어(`galerkin.read_msh`, `simcase.mesh_formats`) 해석 함수를 직접 부르십시오.

## 예제

10 mm 블록 두 개가 나란히 붙어 있고, 하나는 강철, 하나는 알루미늄입니다. 찬 끝은 300 K로 고정하고 뜨거운 끝은 400 K 공기에 닿습니다. Gmsh로 `blocks.msh`를 만듭니다.

```python
import gmsh

gmsh.initialize()
model, occ = gmsh.model, gmsh.model.occ
left, right = occ.addBox(0, 0, 0, 10, 10, 10), occ.addBox(10, 0, 0, 10, 10, 10)
occ.fragment([(3, left)], [(3, right)])                      # so that both share the nodes between them
occ.synchronize()
centre = {(d, t): occ.getCenterOfMass(d, t)[0] for d, t in model.getEntities(2) + model.getEntities(3)}
groups = {(3, "left"): lambda x: x < 10, (3, "right"): lambda x: x > 10,
          (2, "cold"): lambda x: x < 0.1, (2, "hot"): lambda x: x > 19.9}
for (dim, name), inside in groups.items():
    model.addPhysicalGroup(dim, [t for (d, t), x in centre.items() if d == dim and inside(x)], name=name)
gmsh.option.setNumber("Mesh.MeshSizeMax", 6)
model.mesh.generate(3)
gmsh.write("blocks.msh")
```

그 옆에 `model.json`을 둡니다.

```json
{
  "openphysics": "0.3",
  "name": "Two blocks in a row",
  "geometry": {
    "mesh_file": {
      "path": "blocks.msh",
      "format": "gmsh",
      "length_unit": "mm",
      "regions": {"left": "steel", "right": "aluminium"}
    }
  },
  "materials": {
    "steel": {"thermal_conductivity": "50 W/(m K)"},
    "aluminium": {"thermal_conductivity": "160 W/(m K)"}
  },
  "physics": {
    "heat": {
      "type": "thermal.steady3d",
      "prescribed_temperature": {"cold": "300 K"},
      "convection": {"hot": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "400 K"}}
    }
  }
}
```

`simcase validate model.json`은 파일을 읽고 검사한 뒤 찾은 것을 보여 줍니다. 여기에는 지정한 단위로 나타낸 모델의 크기도 있습니다.
**먼저 그 크기를 확인하십시오.** 파일에는 단위가 없고, `m`이어야 할 곳에 `mm`를 써도 아무 경고가 없습니다.

```text
mesh file blocks.msh (gmsh, 53,829 bytes, SHA-256 6ee3a20d4341fce9...): 430 nodes, 1,453 tetrahedra, 20 x 10 x 10 mm, worst quality 0.134
```

`simcase run model.json`은 뜨거운 끝에서 301.295 K를 줍니다. 두 층과 공기층을 직렬로 놓은 값과 같습니다.

## 키

| `geometry.mesh_file`의 키 | 뜻 |
|---|---|
| `path` | 필수: 문서 폴더 아래의 파일. `/`로 씁니다 |
| `format` | 필수: `gmsh`, `abaqus`, `nastran`, `exodus` 가운데 하나 |
| `length_unit` | 필수: 파일 좌표의 단위. `pm nm Angstrom um mm cm m in mil` 가운데 하나 |
| `regions` | 필수: 파일의 모든 영역을 담은 `{영역: 재료}`. 이름은 파일에 적힌 그대로 씁니다 |
| `sha256` | 파일의 SHA-256. 주면 다른 파일을 거부합니다. 요약에는 실제로 쓴 바이트의 해시가 언제나 들어갑니다 |
| `cut_faces` | 바퀴 종류에서만 쓰며 거기서는 필수: 두 절단면 `[low, high]`. `rotation_axis` 둘레로 360/N도 돌리면 첫째가 둘째가 됩니다 |
| `unjoined` | 절점을 함께 쓰지 않고 맞닿은 물체들을 일부러 떼어 놓았으면 `"intended"` ([아래](#맞닿거나-겹친-물체)) |

`mesh` 블록은 없습니다. 더 촘촘한 메시가 필요한 `results.mesh_check`는 거부합니다.

| 형식 | 읽는 것 | 영역 | 면 |
|---|---|---|---|
| Gmsh | 버전 2.2와 4.1, ASCII. 이진 파일은 이름을 밝혀 거부 | 물리 체적(physical volume) | 물리 면(physical surface) |
| Abaqus | 평평한 입력 파일: `*NODE`, `*ELEMENT` `C3D4`, `GENERATE`와 집합의 집합, `*SURFACE`. 파트와 인스턴스는 없음 | `regions`가 이름을 준 요소 집합 | `*SURFACE` 또는 삼각형 집합 |
| Nastran | small·large·free field 벌크 데이터, 기본 좌표계, `ENDDATA`로 끝남 | `CTETRA`의 속성 | `CTRIA3`의 속성 |
| Exodus II | netCDF-3. HDF5 형태는 이름을 밝혀 거부 | 요소 블록 | 측면 집합 |

지지, 하중, 온도는 파일에 있는 면 이름에 줍니다. 이름이 없는 표면 삼각형은 `outer`라는 이름을 받습니다. 파일에 그 이름의 면이 이미 있으면
거부합니다. 삼각형 하나는 이름을 하나만 가질 수 있으므로 겹치는 면은 거부합니다. Gmsh가 내보낸 Abaqus와 Nastran 파일은 이 규칙이나 두 번 쓰인 번호에
걸리므로, Gmsh 메시는 `.msh`로 저장하십시오.

## 바퀴의 한 조각

파일에서 읽은 조각은 절단면이 굽어도 됩니다. 그래서 날개가 절단면 너머로 비틀리거나 기울 수 있고, `rotation_axis`도 아무 방향이나 됩니다. 두 절단면의 절점과
삼각형은 360/N도 돌렸을 때 똑같아야 합니다. [이 Gmsh 스크립트](mechanics_cyclic3d.md#직접-만든-메시를-python에서)가 그런 파일을 만듭니다. 문서에는 다음을 씁니다.

```json
"geometry": {"mesh_file": {"path": "sector.msh", "format": "gmsh", "length_unit": "m", "regions": {"steel": "steel"}, "cut_faces": ["low", "high"]}}
```

## 검사하는 것

말없이 빼거나 잇거나 고치지 않습니다. 다음은 개수를 밝혀 거부합니다.

- 선형(4절점) 사면체가 아닌 요소. 2차 사면체도 거부합니다
- 영역이 없거나 둘인 사면체, 파일에 두 번 있는 사면체, 부피가 없는 사면체, 유한하지 않은 좌표
- 사면체 세 개 이상에 속한 삼각형, 이름은 있으나 표면에 있지 않은 면
- 재료가 없는 영역, 파일에 없는 영역에 준 재료, 대소문자만 다른 이름
- 다른 파일을 가리키는 파일(`*INCLUDE`, `INPUT=`, `INCLUDE`)
- 절점과 요소를 옮기거나 만들거나 잇거나 없앨 수 있는 Abaqus 키워드와 Nastran 카드. `*SYSTEM`, `*NODE, SYSTEM=C`, `*NCOPY`, `*TIE`, 다른 좌표계의 `GRDSET`, `RBE2`, `CONM2`와
  해가 없다고 알려지지 않은 모든 것입니다. 재료, 단면, 지지, 하중, 스텝, 출력은 읽지 않고 지나갑니다. 그것은 문서가 직접 줍니다

요약에 개수를 적는 것은 절점 순서를 바꾼 뒤집힌 사면체와, 어떤 사면체도 쓰지 않아 뺀 절점입니다. 요약에는 가장 나쁜 품질도 있습니다. 정사면체가 1, 납작한
사면체가 0입니다.

Abaqus 파일에는 끝 표시가 없습니다. 마지막 집합에서 잘린 파일도 읽히고 빠진 삼각형은 `outer`가 됩니다. `sha256`을 주십시오.

### 맞닿거나 겹친 물체

맞닿아 있지만 절점을 함께 쓰지 않는 두 물체는 이어지지 않아, 열과 힘과 변위가 그 사이를 지나지 못합니다. 그러면 그럴듯하지만 틀린 답이 나오므로 이런 파일은
`E-MESH-UNJOINED`로 **거부**하고 이름, 넓이, 가장 큰 틈을 알립니다. 메시를 공통 절점에서 이으십시오. Gmsh에서는 `fragment`를 씁니다. 틈이 의도한 것이면
`"unjoined": "intended"`를 주십시오. 그러면 결과에 `W-MESH-UNJOINED`가 남습니다.

서로 마주 보는 면이 두 삼각형의 긴 변의 10분의 1보다 가까우면 맞닿은 것으로 봅니다. 둘 다 12각형 이상으로 그린 축과 구멍이 여기에 들어갑니다. 실제 틈이 그보다
작아도 거부하고, 그보다 크면 말없이 지나갑니다.

블록을 지나가게 그리고 잘라내지 않은 봉처럼 **서로 겹쳐 들어간** 두 물체는 재료가 두 번 있습니다. `"unjoined": "intended"`가 있어도 언제나 거부합니다. 하나에서 다른 하나를
잘라내십시오. Gmsh의 `fragment`가 이 일도 합니다. 변의 10분의 1보다 얕은 겹침은 맞닿은 것으로 보므로 `"intended"`이면 지나가고, 그 얇은 층은 두 번 있습니다.

찾지 못하는 것: 삼각형의 약 100분의 1보다 좁은 접촉, 그리고 한 물체 안의 문제. 물체를 둘로 가르지 않는 이중 절점 균열이나 스스로 겹친 물체가 그렇습니다.

## 어떤 파일을 여는가

문서는 다른 사람에게서 받은 것일 수 있으므로 다른 파일에 닿지 못합니다.

- 경로는 `..`이 없는 상대 경로이고, 파일은 문서 폴더 아래의 보통 파일입니다
- 링크는 어디를 가리키든, 가는 길의 어느 폴더에 있든 거부합니다. 하드 링크는 파일 자체와 구별할 수 없으므로 읽습니다
- 파일은 200 MB까지 한 번만 읽고 모든 것을 그 바이트에서 얻습니다. `Document`는 그 바이트를 지니므로 나중에 파일이 바뀌어도 들어오지 않습니다

**Windows**에서는 메시 파일을 거부합니다. 파일이 폴더 아래에 있는지 보는 검사를 거기서 돌려 보지 않았기 때문입니다. **Studio와 MCP 서버**는 경로를 보지 않고 이
블록을 거부합니다. Python에서 `Document.load(path)`는 폴더를 알고, `Document.from_dict(data, base_directory=folder)`에는 알려 줍니다. 매개변수 맞춤과 최적화는
메시 파일이 있는 문서를 받지 않습니다.

## 크기

200 MB, 사면체 2,000,000개까지입니다. 사면체 1,999,620개를 읽고 검사한 값이며 클라우드 컴퓨터의 코어 하나를 썼습니다.

| 형식 | 파일 | 시간 | 최대 메모리 |
|---|---|---|---|
| Exodus II | 49 MB | 21 s | 1.6 GB |
| Gmsh | 107 MB | 31 s | 1.9 GB |
| Abaqus | 98 MB | 50 s | 2.6 GB |
| Nastran | 104 MB | 46 s | 3.4 GB |

대부분의 종류에서 해석 자체의 한도는 더 작고, 그때의 거부는 이 파일을 가리킵니다.

## 검증

기준은 코드를 쓰기 전에 등록했고, 사례는 `tests/simcase/test_mesh_file.py`에 있습니다.

- **같은 수:** 두 재료의 막대와 비틀린 조각을 네 형식으로 써서 다섯 종류 모두에서, 같은 메시로 Python에서 부른 해석 함수와 비교했습니다. 비트까지 같습니다(Nastran은
  파일의 칸에 적힌 좌표와 비교). Gmsh로 만든 비틀린 조각은 코드를 끝낸 뒤 한 번 돌렸고 똑같았습니다.
- **단위:** 같은 물체를 m, mm, um로 쓰면 좌표는 1e-12, 결과는 1e-9까지 같습니다. 바퀴 고유진동의 `nodal_diameter_share`는 **등록, 미충족**: 반복 해법의
  모드 형상을 따르는 값이라 6e-7입니다.
- **망가진 파일:** 형식마다 무작위 바이트 200개, 앞부분만 올바른 파일 100개, 20바이트를 망친 파일 40개, 1 MB 파일을 20곳에서 자른 것을 0.4 s 안에 거부했습니다. Abaqus에서
  20곳 가운데 하나(파일의 99 %에서 자른 것)는 **등록, 미충족**: 이 형식에는 끝 표시가 없습니다.
- **경로:** 해로운 경로 40개를 거부했고 바깥 파일은 열지 않았습니다. 다른 프로세스가 파일과 폴더를 링크로 바꿔치기하는 동안 4,000번 시도했습니다.
- **맞닿은 물체:** 나누기가 다른 블록 20쌍을 잇거나, 겹치거나, 1e-3 틈을 두거나, 변의 0.12배 틈을 두었습니다. 12각형 구멍 속의 12각형과 17각형 축, 이중 절점으로 갈라진 물체도
  있습니다. 놓친 것도 거짓 경보도 없습니다.
- **겹침:** 무작위 블록 400쌍을 무작위 점 200,000개로 판정한 것과 비교했습니다. 297쌍이 겹치며, 278쌍은 서로 겹쳐 들어간 것으로, 맞닿음 거리보다 얕게 들어간 19쌍은 맞닿은 것으로
  거부했습니다. 말없이 지나간 것은 없고, 나머지 103쌍을 겹쳤다고 한 것도 없습니다. 12–48각형 구멍 속의 12–48각형 축 90개는 겹침이 아니라 맞닿음으로 판정했습니다.
- **면의 일부만 닿는 접촉:** 칸이 하나뿐인 두 블록을 무작위로 놓은 1,491가지 가운데 2가지를 놓쳤고, 둘 다 삼각형의 1 %보다 좁았습니다.

돌려 보지 않은 것: Windows와 macOS, Abaqus·Nastran·Cubit이 직접 쓴 파일.
