# Fixed

## English

- meshloom: **`mesh_plc` with sizes per region and no `ratio` refines.** It passed the kernel a size of 0 when `h` was a mapping from region name to size, so without a `ratio` (or a graded size) it returned the recovered mesh unrefined, though its docstring says `h` alone starts refinement. The output of that call changes: on the chip package (C3) with the die at h = 0.4 and the rest at 0.8 it was the 162 tetrahedra of the recovered mesh, now 6,589 refined ones. `generate3d` always gives a `ratio` and was not affected, nor was any recorded mesh. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **영역별 크기만 주고 `ratio`가 없는 `mesh_plc`도 세분화합니다.** 예전에는 `h`가 영역 이름별 크기 매핑이면 커널에 크기 0을 넘겼습니다. 그래서 `ratio`(나 단계적 크기)가 없으면, docstring은 `h`만으로 세분화가 시작된다고 하는데도 복원한 메시를 세분화하지 않고 돌려주었습니다. 이 호출의 출력은 바뀝니다. 칩 패키지(C3)에서 die를 h = 0.4, 나머지를 0.8로 주면 예전에는 복원 메시의 사면체 162개였고, 이제 세분화한 6,589개입니다. `generate3d`는 늘 `ratio`를 주므로 영향이 없었고, 기록된 메시도 바뀌지 않았습니다. [meshloom 개요](packages/meshloom/overview.md).
