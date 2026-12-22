# Changed

## English

- Studio CAD worker: **on a body of 400 faces or more, the replay for meshing asks the kernel about a free-form face on a copy of that face alone.** The kernel's closest point and outward normal on a spline or revolution face each copy the body they are asked of, for their rollback: 13.6 ms a call on a 663-face part. On such a body the worker now copies each free-form face once per sampling into a body of its own (one open shell with the same surface, loops, edges and vertices) and asks that body instead. The copy's answer can differ from the whole body's in the last bits, because the kernel's search starts from trees over the whole body. A body of fewer faces is still asked whole, so its replies are as before. Replies are byte for byte the same on the 211 mesh settings of the part corpus and on the `--plc` replay of 42 corpus import documents, whose time drops from 709 s to 354 s. On nist_ctc_02_asme1_rc it drops from 169 s to 35 s, and on nist_ctc_02_asme1_ap242-e2 from 146 s to 48 s. Both still end with the same surface refusal. [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- Studio CAD 작업기: **면이 400개 이상인 몸체에서는 메시용 재생이 자유곡면에 대한 질의를 그 면만 담은 사본에 묻습니다.** 스플라인이나 회전면에서 커널의 가장 가까운 점과 바깥 법선은 묻는 몸체를 되돌리기용으로 복사하므로, 663면 부품에서 한 번에 13.6 ms가 걸립니다. 이제 그런 몸체에서는 작업기가 자유곡면을 표본 추출마다 한 번 그 면만의 몸체(같은 곡면·루프·모서리·꼭짓점을 가진 열린 셸 하나)로 복사해 그 몸체에 묻습니다. 커널의 탐색이 몸체 전체에 걸친 트리에서 시작하므로 사본의 답은 마지막 비트에서 몸체 전체의 답과 다를 수 있습니다. 면이 더 적은 몸체는 여전히 전체에 물으므로 응답이 그대로입니다. 부품 말뭉치의 메시 설정 211개와 말뭉치 가져오기 문서 42개의 `--plc` 재생에서 응답이 바이트 단위로 같고, 그 재생 시간은 709초에서 354초로 줄었습니다. nist_ctc_02_asme1_rc는 169초에서 35초로, nist_ctc_02_asme1_ap242-e2는 146초에서 48초로 줄었습니다. 둘 다 여전히 같은 곡면 거부로 끝납니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
