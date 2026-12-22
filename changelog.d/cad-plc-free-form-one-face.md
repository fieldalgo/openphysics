# Changed

## English

- Studio CAD worker (prototype, not for merge): **the replay for meshing asks the kernel about a free-form face on a copy of that face alone.** Each copy is one open shell with the same surface, loops, edges and vertices. On nist_ctc_02_asme1_rc the `--plc` replay at h 58.4 mm drops from 170 s to 43 s, and on nist_ctc_02_asme1_ap242-e2 from 164 s to 49 s, with the same replies. The answers are not bit for bit the whole body's everywhere: 13 of 211 replies of the part corpus's mesh settings differ (lofts, quality figures within 1e-14 relative, the same tetrahedra counts), and on nist_stc_10_asme1_ap242-e2 one face's `deviation_mm` differs in the 17th digit.

## 한국어

- Studio CAD 작업기(시제품, 병합하지 않음): **메시용 재생이 자유곡면에 대한 질의를 그 면만 담은 사본에 묻습니다.** 사본마다 같은 곡면·루프·모서리·꼭짓점을 가진 열린 셸 하나입니다. nist_ctc_02_asme1_rc의 `--plc` 재생(h 58.4 mm)은 170초에서 43초로, nist_ctc_02_asme1_ap242-e2는 164초에서 49초로 줄고 응답은 같습니다. 다만 답이 어디서나 몸체 전체의 답과 비트 단위로 같지는 않습니다. 부품 말뭉치 메시 설정의 응답 211개 중 13개가 다르고(로프트, 품질 수치는 상대 1e-14 이내, 사면체 수는 같음), nist_stc_10_asme1_ap242-e2에서는 면 하나의 `deviation_mm`이 17번째 자리에서 다릅니다.
