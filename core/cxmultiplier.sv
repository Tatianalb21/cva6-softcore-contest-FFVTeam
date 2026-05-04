module cxmultiplier
  import ariane_pkg::*;
#(
    parameter config_pkg::cva6_cfg_t CVA6Cfg = config_pkg::cva6_cfg_empty
) (
    // Subsystem Clock - SUBSYSTEM
    input  logic                             clk_i,
    // Asynchronous reset active low - SUBSYSTEM
    input  logic                             rst_ni,
    // Complex Multiplier transaction ID - Cx Mult
    input  logic [CVA6Cfg.TRANS_ID_BITS-1:0] trans_id_i,
    // Complex Multiplier transaction ID - Cx Mult
    output logic [CVA6Cfg.TRANS_ID_BITS-1:0] cxmult_trans_id_o,
    // Complex Multiplier operation - Cx Mult
    input  fu_op                             operation_i,
    // A operand - Cx Mult
    input  logic [         CVA6Cfg.XLEN-1:0] operand_a_i,
    // B operand - Cx Mult
    input  logic [         CVA6Cfg.XLEN-1:0] operand_b_i,
    // Complex Multiplier instruction is valid - Cx Mult
    input  logic                             cxmult_valid_i,
    // Complex Multiplier result - Cx Mult
    output logic [         CVA6Cfg.XLEN-1:0] result_o,
    // Complex Mutliplier result is valid - Cx Mult
    output logic                             cxmult_valid_o

);

  logic cxmul_valid_op;

  logic signed [15:0] a_re, a_im;
  logic signed [15:0] b_re, b_im;

  logic signed [              31:0] p1_r, p2_r, p3_r, p4_r;
  logic                             valid_s1; // Valid signal for the Stage 1 completition
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] trans_id_s1;

  logic signed [      31:0] real32_d, imag32_d;
  logic signed [      31:0] real_round_d, imag_round_d;
  logic signed [      15:0] real_q15_d, imag_q15_d;
  logic [ CVA6Cfg.XLEN-1:0] result_d;

  logic                             valid_s2;
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] trans_id_s2;
  logic [         CVA6Cfg.XLEN-1:0] result_s2;

  // Flush is handled at mult.sv input arbitration, same as multiplier.sv.
  assign cxmul_valid_op = cxmult_valid_i && (operation_i inside {CXMUL});

  assign a_re = operand_a_i[15: 0];
  assign a_im = operand_a_i[31:16];
  assign b_re = operand_b_i[15: 0];
  assign b_im = operand_b_i[31:16];

  // Stage 1
  always_ff @(posedge clk_i or negedge rst_ni) begin
    if (!rst_ni) begin
      valid_s1    <= 1'b0;
      trans_id_s1 <= '0;
      p1_r        <= '0;
      p2_r        <= '0;
      p3_r        <= '0;
      p4_r        <= '0;
    end else begin
      valid_s1 <= cxmul_valid_op;

      if (cxmul_valid_op) begin
        trans_id_s1 <= trans_id_i;
        p1_r <= a_re * b_re;
        p2_r <= a_im * b_im;
        p3_r <= a_re * b_im;
        p4_r <= a_im * b_re;
      end
    end
  end

  // Stage 2 combinational
  assign real32_d     = p1_r - p2_r;
  assign imag32_d     = p3_r + p4_r;
  assign real_round_d = real32_d + 32'sd16384;
  assign imag_round_d = imag32_d + 32'sd16384;
  assign real_q15_d   = real_round_d >>> 15;
  assign imag_q15_d   = imag_round_d >>> 15;

  // Safe packing for XLEN=32/64
  always_comb begin
    result_d = '0;
    result_d[31:0] = {imag_q15_d, real_q15_d};
  end

  // Stage 2 register
  always_ff @(posedge clk_i or negedge rst_ni) begin
    if (!rst_ni) begin
      valid_s2    <= 1'b0;
      trans_id_s2 <= '0;
      result_s2   <= '0;
    end else begin
      valid_s2    <= valid_s1;
      trans_id_s2 <= trans_id_s1;
      if (valid_s1) result_s2 <= result_d;
    end
  end

  assign result_o        = result_s2;
  assign cxmult_valid_o    = valid_s2;
  assign cxmult_trans_id_o = trans_id_s2;

endmodule