# geminv-lab

Phòng thí nghiệm nhỏ kiểm chứng **crystallization qua lăng kính đối hợp**:
một gem chiều `n` là bộ `k = n+1` đối hợp không điểm cố định trên tập đỉnh
`V` (`|V|` chẵn); nó là crystallization khi xóa mọi cạnh của bất kỳ một màu
nào đồ thị vẫn liên thông. Nhóm màu `G` sinh bởi các đối hợp tác động truyền
dẫn khi gem liên thông nên `|V|` chia hết `|G|`; đẳng thức `|G| = |V|`
(Cayley gem / Cayley crystallization) nghĩa là tác động chính quy.

Nguồn cảm hứng: Anshu Agarwal, Nafaa Chbili, Raju Kumar Gupta,
*Crystallizations Through the Lens of Involutions* (arXiv:2612.37195,
nộp 22/12/2026). Lab **chỉ đọc abstract**: không tái lập phân loại đa tạp
nhận Cayley crystallization của tác giả (chiều 2: mặt định hướng được và
RP²; chiều ≥3: Sⁿ, RPⁿ, (S¹)ⁿ và đa tạp hyperbolic tetrahedral khi n=3).
Lab dựng lại tường minh các đối tượng và kiểm chứng bằng census chính xác
(có trọng số quỹ đạo), xây dựng tường minh và lấy mẫu có seed.
Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests   # 29 test
python3 -m benchmarks.bench             # 8 bảng số liệu
```

## Phát hiện chính (số liệu từ benchmark, seed cố định)

- **χ bị ép bởi |V| ở chiều 2**: crystallization ⇒ mỗi cặp màu liên thông
  ⇒ mỗi cặp có đúng 1 chu trình hai màu ⇒ `χ = 3 − |V|/2` chính xác.
  Census xác nhận mọi crystallization tại |V| = 4, 6, 8, 10, 12 đều có
  χ = 1, 0, −1, −2, −3 tương ứng; tính hai phía (định hướng được) là
  tự do duy nhất còn lại: |V|=6 có 120 torus (hai phía) so 360 chai Klein,
  |V|=10 có 3.072 genus 2 so 53.760 không định hướng được (chuẩn hoá g₀).
- **Cayley crystallization chiều 2 chỉ ở |V| ≡ 2 (mod 4) hoặc |V|=4**:
  census chuẩn hoá: |V|=4 có 6 (toàn bộ là RP², nhãn Coxeter (2,2,2)),
  |V|=6 có 120 (toàn bộ torus, nhãn (3,3,3)), |V|=8 có **0**, |V|=10 có
  1.152 (toàn bộ genus 2 hai phía), |V|=12 có **0** dù có 5.176.320
  crystallization. Lý do lab tự suy ra: Cayley + crystallization ⇒ mỗi
  cặp đối hợp sinh toàn bộ `G`, mà hai đối hợp chỉ sinh nhóm dihedral,
  nên `G` dihedral; ba phản xạ của `D_m` với `m` chẵn không thể từng
  cặp sinh `D_m` (hiệu lẻ, lẻ ⇒ hiệu thứ ba chẵn), trừ `m=2` (RP²).
  Chai Klein và mặt không định hướng được χ≤−1 không bao giờ Cayley
  trong miền census — khớp danh sách phân loại trong abstract.
- **Xây dựng dihedral đạt mọi genus**: ba phản xạ của `D_m`, `m = 2g+1`
  lẻ, cho Cayley crystallization genus `g` tại `|V| = 4g+2`, nhãn
  Coxeter `(m,m,m)`, χ `= 2−2g` — kiểm chứng m=3..21; `m` chẵn cho 0
  crystallization mọi bộ ba. Số bộ ba đạt được: toàn bộ khi `m` nguyên
  tố (m=13: 286/286), chỉ 27/84 khi m=9 và 60/455 khi m=15 (hiệu phải
  nguyên tố cùng nhau với `m`).
- **Tỉ lệ |G|/|V|**: luôn nguyên khi liên thông (0 vi phạm mọi census).
  Chiều 2 |V|=6: tỉ lệ 1/2/4 với số lượng 480/1.080/1.440; |V|=8 xuất
  hiện tỉ lệ 21 (2.688 bộ, nhóm cấp 168) — tỉ lệ nhảy vọt không đơn điệu.
  Cayley (tỉ lệ 1) là thiểu số: 480/9.984 bộ liên thông tại |V|=8.
- **Chiều 3 (k=4)**: |V|=4 mọi crystallization (54) đều trùng đối hợp
  (chỉ có 3 đối hợp trên 4 đỉnh) và đều Cayley; |V|=6 (chuẩn hoá) 72
  Cayley crystallization vẫn toàn trùng đối hợp; **|V|=8 mới xuất hiện
  192 Cayley crystallization với 4 đối hợp phân biệt**, mẫu χ residue
  (0,0,0,0) hai phía (144) và (2,2,2,2) hai phía (48) — hai mẫu ứng
  viên tự nhiên cho (S¹)³ và S³ trong danh sách phân loại, lab không
  khẳng định đồng phôi. Mọi Cayley crystallization |V|≤8 đều hai phía.
- **Nhóm có tên**: k=3 không nhóm nào trong D8/S4/A5/S5/S4×Z2 có Cayley
  crystallization (đúng lý do dihedral ở trên); k=4 thì dồi dào:
  D8 đúng 1, S4 có 15 (3 hai phía), A5 có 555 (toàn bộ không hai phía —
  A5 không có nhóm con chỉ số 2 nên không có đồng cấu chẵn lẻ), S5 có
  570, S4×Z2 có 90. Nhãn Coxeter của A5 chạm (3,3,5,5,5,5).
- **Đối hợp trùng nhau**: k=3 crystallization trùng đối hợp chỉ tồn tại
  tại |V|=2 (χ=2, mặt cầu — khớp khẳng định abstract); k=4 trùng đối
  hợp vẫn crystallization được ở |V|=4, 6, 8 (13.680/818.160 tại |V|=8).
- **Ngẫu nhiên**: crystallization là điển hình ở k=4 (319/400 tại
  |V|=12, 368/400 tại |V|=24) nhưng hiếm ở k=3 (23/400 tại |V|=10,
  3/400 tại |V|=40); Cayley gần như không bao giờ ngẫu nhiên (1/400 tại
  |V|=10, 0 ở các cấu hình còn lại) và nhóm màu ngẫu nhiên vượt cap
  5.000 gần như luôn khi |V|≥20 — Cayley là hiện tượng cấu trúc.

## Kỹ thuật census

Chuẩn hoá `g₀ = (0 1)(2 3)…` và rút `g₁` theo quỹ đạo của centralizer
của `g₀` (quỹ đạo = kiểu chu trình của hợp hai ghép cặp), đếm có trọng
số chính xác: lát chuẩn hoá |V|=6 bằng đúng census có nhãn chia 15.
Nhờ đó census |V|=12 (108.056.025 bộ có trọng số) chạy vài giây.
Cap thứ tự nhóm tại `|V|` đủ để quyết định Cayley.

## Giới hạn

Chỉ đọc abstract; không tái lập phân loại, hệ Coxeter hữu hạn cho gem
mặt cầu, hay khẳng định suspension. Mẫu χ residue chỉ là bất biến tổ
hợp, không chứng minh đồng phôi với đa tạp trong danh sách phân loại.
Census chiều 3 dừng ở |V|=8; nhóm có tên dừng ở cấp 120.

## English summary

Exact small census of gems/crystallizations as tuples of fixed-point-free
involutions, inspired by arXiv:2612.37195 (abstract only). In dimension 2,
χ = 3 − |V|/2 is forced; Cayley crystallizations exist at |V| = 4 (RP²),
6 (torus), 10 (genus 2) but none at |V| = 8 or 12, because a Cayley
crystallization forces a dihedral color group; dihedral reflections give
every orientable genus at |V| = 4g+2. In dimension 3, distinct-involution
Cayley crystallizations first appear at |V| = 8 (192 of them), and named
groups (D8, S4, A5, S5, S4×Z2) yield many k=4 examples but no k=3 ones.
Pure standard-library Python; 29 tests, 8 benchmark tables.
