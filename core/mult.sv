

module mult
  import ariane_pkg::*;
#(
    parameter config_pkg::cva6_cfg_t CVA6Cfg = config_pkg::cva6_cfg_empty,
    parameter type fu_data_t = logic
) (
    // Subsystem Clock - SUBSYSTEM
    input  logic                                 clk_i,
    // Asynchronous reset active low - SUBSYSTEM
    input  logic                                 rst_ni,
    // Flush - CONTROLLER
    input  logic                                 flush_i,
    // FU data needed to execute instruction - ISSUE_STAGE
    input  fu_data_t                             fu_data_i,
    // Mult instruction is valid - ISSUE_STAGE
    input  logic                                 mult_valid_i,
    // Mult result - ISSUE_STAGE
    output logic     [         CVA6Cfg.XLEN-1:0] result_o,
    // Mult result is valid - ISSUE_STAGE
    output logic                                 mult_valid_o,
    // Mutl is ready - ISSUE_STAGE
    output logic                                 mult_ready_o,
    // Mult transaction ID - ISSUE_STAGE
    output logic     [CVA6Cfg.TRANS_ID_BITS-1:0] mult_trans_id_o
);
  logic mul_valid;
  logic div_valid;
  logic cxmul_valid;
  logic div_ready_i;  // receiver of division result is able to accept the result
  logic div_in_ready;
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] mul_trans_id;
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] div_trans_id;
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] cxmul_trans_id;
  logic [CVA6Cfg.XLEN-1:0] mul_result;
  logic [CVA6Cfg.XLEN-1:0] div_result;
  logic [CVA6Cfg.XLEN-1:0]          cxmul_result;

  logic div_valid_op;
  logic mul_valid_op;
  logic cxmul_valid_op;

  // One-entry skid buffer for pipelined mul/cxmul completion collisions.
  logic                             pending_valid_q, pending_valid_d;
  logic [CVA6Cfg.TRANS_ID_BITS-1:0] pending_trans_id_q, pending_trans_id_d;
  logic [CVA6Cfg.XLEN-1:0]          pending_result_q, pending_result_d;
  logic                             pending_overflow;
  // Input Arbitration

  assign mul_valid_op = ~flush_i && mult_valid_i && (fu_data_i.operation inside { MUL, MULH, MULHU, MULHSU, MULW, CLMUL, CLMULH, CLMULR });

  assign div_valid_op = ~flush_i && mult_valid_i && (fu_data_i.operation inside { DIV, DIVU, DIVW, DIVUW, REM, REMU, REMW, REMUW });

  // --------- NEW SUB MODULE

  assign cxmul_valid_op =  ~flush_i && mult_valid_i && (fu_data_i.operation inside { CXMUL });

  // ------------------------

  // ---------------------
  // Output Arbitration
  // ---------------------
  // Keep divider back-pressured whenever pipelined multipliers or a buffered result are present.
  // The divider can hold its result until accepted, while mul/cxmul valid pulses need protection.
  assign div_ready_i = ~(mul_valid || cxmul_valid || pending_valid_q);

  // Output select priority:
  // 1) live mul/cxmul completions, 2) buffered completion, 3) divider.
  always_comb begin
    mult_trans_id_o = '0;
    result_o        = '0;
    mult_valid_o    = 1'b0;

    if (mul_valid) begin
      mult_trans_id_o = mul_trans_id;
      result_o        = mul_result;
      mult_valid_o    = 1'b1;
    end else if (cxmul_valid) begin
      mult_trans_id_o = cxmul_trans_id;
      result_o        = cxmul_result;
      mult_valid_o    = 1'b1;
    end else if (pending_valid_q) begin
      mult_trans_id_o = pending_trans_id_q;
      result_o        = pending_result_q;
      mult_valid_o    = 1'b1;
    end else if (div_valid) begin
      mult_trans_id_o = div_trans_id;
      result_o        = div_result;
      mult_valid_o    = 1'b1;
    end
  end

  // If a new collision occurs while the skid entry is already occupied, one result would be lost.
  // Stall issue when pending is occupied and keep this assertion to catch unexpected overflow.
  assign pending_overflow = pending_valid_q && mul_valid && cxmul_valid;

  // ---------------------
  // Complex Multiplication
  // ---------------------
  cxmultiplier #(
    .CVA6Cfg(CVA6Cfg)
  ) i_cx_multiplier(
    .clk_i,
    .rst_ni,
    .trans_id_i      (fu_data_i.trans_id),
    .operation_i      (fu_data_i.operation),
    .operand_a_i      (fu_data_i.operand_a),
    .operand_b_i      (fu_data_i.operand_b),
    .result_o         (cxmul_result),
    .cxmult_valid_i   (cxmul_valid_op),
    .cxmult_valid_o   (cxmul_valid),
    .cxmult_trans_id_o(cxmul_trans_id)
  );

  // ---------------------
  // Multiplication
  // ---------------------
  multiplier #(
      .CVA6Cfg(CVA6Cfg)
  ) i_multiplier (
      .clk_i,
      .rst_ni,
      .trans_id_i     (fu_data_i.trans_id),
      .operation_i    (fu_data_i.operation),
      .operand_a_i    (fu_data_i.operand_a),
      .operand_b_i    (fu_data_i.operand_b),
      .result_o       (mul_result),
      .mult_valid_i   (mul_valid_op),
      .mult_valid_o   (mul_valid),
      .mult_trans_id_o(mul_trans_id)
  );

  // ---------------------
  // Division
  // ---------------------
  logic [CVA6Cfg.XLEN-1:0]
      operand_b,
      operand_a;  // input operands after input MUX (input silencing, word operations or full inputs)
  logic [CVA6Cfg.XLEN-1:0] result;  // result before result mux

  logic                    div_signed;  // signed or unsigned division
  logic                    rem;  // is it a reminder (or not a reminder e.g.: a division)
  logic word_op_d, word_op_q;  // save whether the operation was signed or not

  // is this a signed op?
  assign div_signed = fu_data_i.operation inside {DIV, DIVW, REM, REMW};
  // is this a modulo?
  assign rem        = fu_data_i.operation inside {REM, REMU, REMW, REMUW};

  // prepare the input operands and control divider
  always_comb begin
    // silence the inputs
    operand_a = '0;
    operand_b = '0;
    // control signals
    word_op_d = word_op_q;

    // we've go a new division operation
    if (mult_valid_i && fu_data_i.operation inside {DIV, DIVU, DIVW, DIVUW, REM, REMU, REMW, REMUW}) begin
      // is this a word operation?
      if (CVA6Cfg.IS_XLEN64 && (fu_data_i.operation == DIVW || fu_data_i.operation == DIVUW || fu_data_i.operation == REMW || fu_data_i.operation == REMUW)) begin
        // yes so check if we should sign extend this is only done for a signed operation
        if (div_signed) begin
          operand_a = sext32to64(fu_data_i.operand_a[31:0]);
          operand_b = sext32to64(fu_data_i.operand_b[31:0]);
        end else begin
          operand_a = fu_data_i.operand_a[31:0];
          operand_b = fu_data_i.operand_b[31:0];
        end

        // save whether we want sign extend the result or not, this is done for all word operations
        word_op_d = 1'b1;
      end else begin
        // regular op
        operand_a = fu_data_i.operand_a;
        operand_b = fu_data_i.operand_b;
        word_op_d = 1'b0;
      end
    end
  end

  // ---------------------
  // Serial Divider
  // ---------------------
  serdiv #(
      .CVA6Cfg(CVA6Cfg),
      .WIDTH  (CVA6Cfg.XLEN)
  ) i_div (
      .clk_i    (clk_i),
      .rst_ni   (rst_ni),
      .id_i     (fu_data_i.trans_id),
      .op_a_i   (operand_a),
      .op_b_i   (operand_b),
      .opcode_i ({rem, div_signed}),   // 00: udiv, 10: urem, 01: div, 11: rem
      .in_vld_i (div_valid_op),
      .in_rdy_o (div_in_ready),
      .flush_i  (flush_i),
      .out_vld_o(div_valid),
      .out_rdy_i(div_ready_i),
      .id_o     (div_trans_id),
      .res_o    (result)
  );

  // Stalling issue while pending is occupied guarantees the skid entry gets drained.
  assign mult_ready_o = div_in_ready && ~pending_valid_q;

  // Result multiplexer
  // if it was a signed word operation the bit will be set and the result will be sign extended accordingly
  assign div_result = (CVA6Cfg.IS_XLEN64 && word_op_q) ? sext32to64(result) : result;

  // ---------------------
  // Registers
  // ---------------------
  always_ff @(posedge clk_i or negedge rst_ni) begin
    if (~rst_ni) begin
      word_op_q <= '0;
      pending_valid_q    <= 1'b0;
      pending_trans_id_q <= '0;
      pending_result_q   <= '0;
    end else if (flush_i) begin
      word_op_q <= '0;
      pending_valid_q    <= 1'b0;
      pending_trans_id_q <= '0;
      pending_result_q   <= '0;
    end else begin
      word_op_q <= word_op_d;
      pending_valid_q    <= pending_valid_d;
      pending_trans_id_q <= pending_trans_id_d;
      pending_result_q   <= pending_result_d;
    end
  end

  // Skid buffer update:
  // - consume buffered result when no live mul/cxmul completion is present
  // - enqueue lower-priority cxmul result on mul/cxmul same-cycle collision
  always_comb begin
    pending_valid_d    = pending_valid_q;
    pending_trans_id_d = pending_trans_id_q;
    pending_result_d   = pending_result_q;

    if (!mul_valid && !cxmul_valid && pending_valid_q) begin
      pending_valid_d = 1'b0;
    end

    if (mul_valid && cxmul_valid && !pending_valid_q) begin
      pending_valid_d    = 1'b1;
      pending_trans_id_d = cxmul_trans_id;
      pending_result_d   = cxmul_result;
    end
  end

  // pragma translate_off
  assert property (@(posedge clk_i) !pending_overflow)
  else $error("mult.sv skid buffer overflow: mul/cxmul collision while pending entry occupied.");
  // pragma translate_on
endmodule