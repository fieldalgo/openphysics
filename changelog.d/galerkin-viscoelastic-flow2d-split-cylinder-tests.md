# Changed

## English

- `galerkin`: **The viscoelastic flow cylinder gates run one case per file.** The V6 drag study, V7 and its post hoc density runs, and V9 (d) were in files of up to 1.8 hours. Each case is now a file of its own and is solved from the solver's start, not continued from the previous Weissenberg number. The longest file took 35 minutes with three running at once. Cases, meshes and bounds are unchanged. Every drag is the same as before to 4e-13 relative. The two contraction files keep their length. [Viscoelastic flow](docs/packages/galerkin/viscoelastic_flow2d.md).

## 한국어

- `galerkin`: **점탄성 유동 원기둥 기준을 파일 하나에 한 경우씩 돌립니다.** V6 끌림 연구, V7과 그 사후 밀도 실행, V9 (d)는 최대 1.8시간 걸리는 파일에 있었습니다. 이제 각 경우가 자기 파일이며, 앞 바이센베르크 수에서 잇지 않고 해석기의 시작에서 풉니다. 가장 긴 파일은 셋을 함께 돌릴 때 35분 걸렸습니다. 경우, 메시, 한계는 그대로입니다. 모든 끌림이 이전과 상대 4e-13 안에서 같습니다. 두 수축 파일의 길이는 그대로입니다. [점탄성 유동](packages/galerkin/viscoelastic_flow2d.md).
