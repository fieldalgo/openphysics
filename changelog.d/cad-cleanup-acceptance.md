# Added

## English

- `simcase`: **acceptance cases for CAD clean-up and regions (version 16 stages 8c and 8d), registered before implementation.** The corpus `tests/simcase/cad_cleanup_cases.json` holds 44 cases: the open-shell listing on hand-made STEP files with known gaps (IO), `repair` with sewing, a patched face, its limits, lids closed by extension, a result without volume and a surface model that is not repaired (CR), `defeature` of holes, fillets and a chamfer on a plate, with `keep`, a countersunk hole the kernel cannot remove, a boss and the defeatured plate's steady heat (CD), box, cylinder and sphere enclosures with a heat run through a bonded region (RE), cavities of a hollow sphere and a box with two voids (RC), and the planned enclosure around an assembly: two instances apart and touching, a turned rod and a turned plate (RA). Every expected value comes from the construction or a closed form, and gaps in the contract text are listed beside the cases. [Clean-up and region acceptance](docs/packages/simcase/cad_cleanup_acceptance.md).

## 한국어

- `simcase`: **CAD 정리와 영역(버전 16의 8c·8d단계)의 수용 사례를 구현 전에 등록했습니다.** 모음 `tests/simcase/cad_cleanup_cases.json`은 사례 44개를 담습니다: 틈을 아는 손수 만든 STEP 파일의 열린 껍질 목록(IO), 봉합·면 덧댐·한계·연장으로 닫히는 뚜껑·부피 없는 결과·repair로 넘기지 않는 표면 모델의 `repair`(CR), 판의 구멍·필렛·모따기를 지우는 `defeature`와 `keep`, 커널이 지우지 못하는 접시 구멍, 보스, 단순화한 판의 정상 열(CD), 상자·원통·구 둘러싸기와 접착 영역을 지나는 열(RE), 속 빈 구와 빈 곳 둘인 상자의 공동(RC), 계획 중인 조립체 둘러싸기(떨어진·닿은 두 인스턴스, 돌린 막대와 돌린 판, RA). 기대값은 모두 구성이나 닫힌 꼴에서 나오고, 계약 글의 빈틈은 사례 곁에 적었습니다. [정리와 영역 수용 기준](packages/simcase/cad_cleanup_acceptance.md).
