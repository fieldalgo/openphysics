# Added

## English

- `simcase`: **a timing case for the replay of NIST CTC-05 (X3t).** It replays X3's part for meshing at h 8 mm and fails if the replay takes more than 16.75 s. That is 0.8 of version 7's 20.94 s worker limit for this file, written as an absolute number: a drift alarm that stage 7c's raised replay-for-meshing limit (30.935 s) does not loosen (stage 7c section 3.4). The part runner's `replay_plc` step takes `time_max_s` for it. [CAD part acceptance](docs/packages/simcase/cad_part_acceptance.md).

## 한국어

- `simcase`: **NIST CTC-05 replay의 시간 사례(X3t).** X3의 부품을 h 8 mm로 메시용 replay하고, 16.75 s를 넘기면 실패합니다. 이는 이 파일에 대한 버전 7 작업기 한도 20.94 s의 0.8을 절대값으로 적은 것으로, 7c단계가 올린 메시용 replay 한도(30.935 s)가 느슨하게 하지 않는 변화 경보입니다(7c단계 3.4절). 부품 실행기의 `replay_plc` 단계가 이를 위해 `time_max_s`를 받습니다. [CAD 부품 인수](packages/simcase/cad_part_acceptance.md).
