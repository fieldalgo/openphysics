# Changed

## English

- CAD import listing: **judging a closed solid the kernel's check fails (its hand-over to a `repair`, its cones' apex rows, whether an import may accept it) no longer runs SMLib's whole check again on a body already checked.** The import's own checks of the solid as read, as snapped and as repaired already give SMLib's report, and the judgments read their failed tests from it. Where only the record's checks were wanted, they no longer run SMLib's check alongside. A solid failing after the import's repair is now checked three times rather than up to seven. The listing's answers are the same, to the byte.

## 한국어

- CAD 가져오기 목록: **커널 검사에 걸린 닫힌 솔리드를 판정할 때(`repair`에 넘기기, 원뿔 꼭짓점 줄, 가져오기가 받아들일 수 있는지) 이미 검사한 바디에 SMLib의 전체 검사를 다시 하지 않습니다.** 가져오기가 읽은 그대로, 맞춘 뒤, 수리한 뒤의 솔리드에 하는 검사가 이미 SMLib의 보고를 주고, 판정은 거기서 실패한 시험을 읽습니다. 레코드 검사만 필요한 곳에서는 SMLib 검사를 함께 하지 않습니다. 가져오기의 수리 뒤에도 걸리는 솔리드는 이제 일곱 번까지가 아니라 세 번 검사합니다. 목록의 답은 바이트까지 같습니다.
