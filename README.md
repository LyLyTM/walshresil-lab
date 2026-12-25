# walshresil-lab

Walsh support, co-support và resilience cổ điển của hàm Boolean, census
exact ở quy mô nhỏ: toàn bộ 65.536 hàm 4 biến, nhiễu lật bit từ hàm
tuyến tính/majority (n = 5, 6, 7), lật cả coset affine, phép biến đổi
affine mở rộng (EA), và các họ có cấu trúc kèm algebraic immunity (AI)
tính exact bằng hạng GF(2).

**English summary.** Exact census of Walsh support and classical
resilience of Boolean functions, self-formalised from the abstract of
Méaux (arXiv:2612.40694). All 65,536 four-variable functions: support
sizes take only the five values {1, 4, 8, 10, 16}; resilience
distribution is {-1: 52666, 0: 12648, 1: 212, 2: 8, 3: 2}; bent
functions number 896 and plateaued functions 2048. Resilience 1 forces
support at most 4 (co-support at least 12, far beyond the radius-1 ball
of size 5 that the definition alone requires), max nonlinearity by
resilience is 6/4/4/0/0, and the 200 nonlinear 1-resilient functions
all have optimal algebraic immunity 2. Parseval, Siegenthaler's bound
and Walsh divisibility hold with zero violations on the full census.
Under extended-affine moves support size and nonlinearity are invariant
(0 violations in 3 x 65,536 moves) while classical resilience moves
both ways (e.g. 1 -> 3 and 3 -> 1, four times each) — the phenomenon
extended resilience is designed to fix. Flipping k <= 4 bits of a linear
function or of majority (n = 5, 6, 7) never reaches resilience 1; odd k
always unbalances and makes the support full. Flipping an affine coset
of dimension d in n = 6 gives support exactly 2^(6-d) and nonlinearity
exactly 2^d, still resilience at most 0. Majority has optimal
AI (3 at n = 5, 4 at n = 7) but resilience 0; flipping the two weight
shells of maj7 yields a quadratic with nonlinearity 56. Swap
hill-climbing finds 1-resilient functions with optimal AI at n = 6
(support 38, nonlinearity 20), while random balanced functions are
essentially never 1-resilient (1/1000 at n = 5, 0/1000 at n = 6).
Pure standard library; 26 unit tests; benchmark of 10 tables in about
96 seconds.

## Nguồn và phạm vi

- Bài báo: Pierrick Méaux, *Extended Resilience and Walsh-Support
  Constructions of Boolean Functions*, arXiv:2612.40694 (nộp
  24/12/2026), https://arxiv.org/abs/2612.40694
- Chỉ đọc abstract của bài báo trên. Abstract khẳng định: nhiễu nhỏ
  trong bảng chân trị của hàm tuyến tính/majority tạo Walsh support có
  cấu trúc kiểm soát được và co-support lớn (điều kiện cần cho
  resilience cao); bài báo giới thiệu extended resilience, một khái
  niệm bất biến dưới tương đương affine mở rộng, để nghiên cứu
  resilience cùng nonlinearity, bậc đại số và algebraic immunity
  (khẳng định tác giả).
- Lab này **không** tái lập định nghĩa extended resilience hay các
  construction của bài báo — chúng cần toàn văn. Nó tự hình thức hoá
  từ nguyên lý đầu tiên: `W_f(a) = sum_x (-1)^(f(x) + a·x)` bằng FWHT
  nguyên, resilience cổ điển `t` là `W_f(a) = 0` với mọi `wt(a) <= t`
  (không cân bằng ghi -1), nonlinearity `2^(n-1) - max|W|/2`, bậc đại
  số qua biến đổi Möbius/ANF, AI là bậc nhỏ nhất của annihilator khác
  0 của `f` hoặc `f+1` tính bằng hạng GF(2) exact. Các số dưới đây là
  census/kiểm chứng của lab, không phải định lý của bài báo.

## Phát hiện chính

1. **Census n = 4 trọn vẹn.** Resilience: {-1: 52666, 0: 12648,
   1: 212, 2: 8, 3: 2} — chỉ 222/65536 hàm có resilience >= 1, và
   resilience 2, 3 chỉ là hàm affine (parity 3/4 biến). Cỡ support chỉ
   nhận 5 giá trị {1: 32, 4: 1120, 8: 3840, 10: 26880, 16: 33664};
   nonlinearity {0: 32, 1: 512, 2: 3840, 3: 17920, 4: 28000, 5: 14336,
   6: 896}; 896 hàm bent; hàm plateaued 2048 (mức |W| = 4/8/16 là
   896/1120/32). Cặp (support, nl) chỉ có 8 tổ hợp: (1,0), (4,4),
   (8,2), (10,4), (16,1), (16,3), (16,5), (16,6).
2. **Co-support lớn là điều kiện cần mạnh hơn định nghĩa.**
   Resilience 1 ép support <= 4, tức co-support >= 12, trong khi định
   nghĩa chỉ đòi 5 điểm triệt tiêu (quả cầu bán kính 1). Resilience 0
   ép support <= 10. Nonlinearity tối đa theo resilience -1/0/1/2/3 là
   6/4/4/0/0: cân bằng đã cắt nl từ 6 xuống 4, resilience 1 giữ được 4
   nhưng chỉ với support 4.
3. **AI tối ưu đi cùng resilience 1 được ở n = 4.** 200 hàm phi tuyến
   resilience 1 đều có AI = 2 = ceil(4/2) tối ưu; 12 hàm còn lại là
   affine AI = 1. Phân phối AI toàn census {0: 2, 1: 10582, 2: 54952}.
4. **Ba ràng buộc cổ điển khớp tuyệt đối.** Parseval
   `sum W^2 = 256`, Siegenthaler `res + deg <= 3` (khi 0 <= res < 3),
   và tính chia hết Walsh (mọi W chẵn; cân bằng thì chia hết cho 4;
   bậc d thì chia hết cho `2^ceil(4/d)`) đều 0 vi phạm trên 65.536 hàm.
5. **Resilience cổ điển không bất biến EA — đúng động cơ của bài báo.**
   Ba phép EA (hoán vị biến, cộng affine, hợp hai phép) trên toàn
   census: cỡ support và nonlinearity bất biến tuyệt đối (0 vi phạm),
   bậc chỉ đổi trong nhóm affine/hằng số (8 ca), nhưng resilience đổi
   cả hai chiều: (-1->0 và 0->-1 mỗi chiều 15.792 ca, 0->1: 160,
   1->0: 160, 1->3: 4, 3->1: 4, 0->2: 8, 2->0: 8). Ví dụ nhỏ nhất:
   parity 4 biến resilience 3, cộng x0 thành parity 3 biến resilience
   2, support vẫn 1.
6. **Lật ít bit không bao giờ chạm resilience 1.** Lật k = 1..4 bit của
   x0 (n = 5) hay majority (n = 5), k = 1..3 (n = 6), k = 1..2
   majority n = 7: resilience tối đa luôn 0. Lật k lẻ luôn phá cân bằng
   và làm support đầy (32/64/128); lật 2 bit của x0 cho support đúng
   16 (n = 5) / 32 (n = 6) mọi ca; lật 2 bit của maj5 cho support
   {10: 15, 16: 1, 20: 180, 21: 240, 24: 60}, tốt nhất là lật hai cực
   (0, 31) đạt nl 12 support 16. Kiểm tra mở rộng ngoài benchmark: lật
   6 bit n = 5 (906.192 ca mỗi hàm gốc) cũng không ca nào resilience 1.
7. **Lật coset affine: support kiểm soát exact, resilience vẫn 0.**
   Lật một coset affine chiều d của x0 ở n = 6 (mọi coset phân biệt):
   support đúng `2^(6-d)` mọi ca (64/32/16/8/4 tại d = 0..4),
   nonlinearity đúng `2^d` (1/2/4/8/16), resilience
   tối đa 0. Cấu trúc support kiểm soát được như abstract mô tả, nhưng
   riêng họ này không tự sinh resilience.
8. **Majority: AI tối ưu, resilience 0; lật vỏ trọng số thành bậc hai.**
   maj5 (support 16, nl 10, deg 4, AI 3) và maj7 (support 64, nl 44,
   deg 4, AI 4) đều AI tối ưu nhưng resilience 0 vì W trên lớp trọng
   số 1 khác 0 (12 và 40). Lật hai vỏ wt <= 1 và wt >= 6 của maj7 cho
   hàm bậc hai support 64, nl 56, resilience 0, AI 2. Họ bậc hai
   x0x1+x2x3+x4 (n = 5) đạt nl 12 support 16 nhưng AI 2, resilience 0;
   bent6 nl 28 support đầy, không cân bằng.
9. **Resilience 1 tồn tại với support lớn, nhưng ngẫu nhiên gần như
   không gặp.** Hill-climbing hoán đổi cân bằng trên
   `sum_{wt(a)<=1} W(a)^2` (seed cố định) tìm được n = 6: resilience 1,
   support 38, nl 20, deg 4, AI 3 tối ưu sau 9 bước; n = 7:
   resilience 1, support 81, nl 48, deg 5, AI 3. Trong khi hàm cân bằng
   ngẫu nhiên: resilience 1 chỉ 1/1000 (n = 5), 0/1000 (n = 6),
   0/300 (n = 7, 8); support ngẫu nhiên tập trung quanh 22/51/108/228.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 -m benchmarks.bench
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Việc tiếp theo (v0.2)

- Đọc toàn văn: định nghĩa extended resilience, kiểm bất biến EA của
  nó trên census n = 4 và đối chiếu construction nhiễu gốc.
- Census resilience/support n = 5 theo lớp tương đương EA/Affine thay
  vì liệt kê 2^32 hàm; đếm số lớp resilience 1 và support tối đa thật
  của chúng.
- Tìm kiếm resilience 2 ở n = 6, 7 bằng hill-climbing/annealing có
  chứng chỉ; AI tối ưu đồng thời resilience 2.
- Lật coset affine của majority và của bent; họ nhiễu hai coset.
