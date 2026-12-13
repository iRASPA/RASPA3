"""Compile the pinned MBX energy expression into a dependency-level FP64 program."""
import ast
import heapq
from collections import defaultdict

def _build_schedule(source, nvars, ncoeff):
    """Parse the pinned expression and allocate forward slots by lifetime."""
    named = {}
    operations = []
    levels = {}
    # Leaf IDs are negative; variable and coefficient leaves share the first slots.
    def expression(node):
        if isinstance(node, ast.Name):
            return named[node.id]
        if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name):
            index = node.slice.value
            if isinstance(index, ast.AST):index = index.value
            if node.value.id == 'x' and 0 <= index < nvars:
                return -1 - index
            if node.value.id == 'a' and 0 <= index < ncoeff:
                return -1 - nvars - index
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Mult)):
            left, right = expression(node.left), expression(node.right)
            ident = len(operations)
            operations.append((left, right, isinstance(node.op, ast.Mult)))
            levels[ident] = 1 + max(levels.get(left, 0), levels.get(right, 0))
            return ident
        raise ValueError('Unexpected node in pinned energy expression: ' + ast.dump(node))

    body = source[source.index('{') + 1:source.rindex('}')]
    for statement in body.strip().split(';'):
        line = ' '.join(statement.split())
        if not line:continue
        if line.startswith('return '):
            result = expression(ast.parse(line[7:], mode='eval').body)
        else:
            name, rhs = line[len('const double '):].split(' = ',1)
            named[name] = expression(ast.parse(rhs, mode='eval').body)
    # Postpone each operation until its first consumer. This reduces simultaneous
    # temporary values without extending the longest chain or reassociating sums.
    deadline = {}
    for ident in range(len(operations)-1, -1, -1):
        if ident in deadline:
            levels[ident] = deadline[ident]
        for arg in operations[ident][:2]:
            if arg >= 0:
                deadline[arg] = min(deadline.get(arg, levels[ident]), levels[ident]-1)
    batches = defaultdict(list)
    free_after = defaultdict(list)
    last_read = {}
    for ident,(left,right,_) in enumerate(operations):
        level=levels[ident];batches[level].append(ident)
        for arg in (left,right):
            if arg>=0:last_read[arg]=max(last_read.get(arg,0),level)
    for ident,level in last_read.items():free_after[level].append(ident)
    slots = {}; avail = []; slot_count = nvars + ncoeff
    def slot(arg):return -arg-1 if arg<0 else slots[arg]
    instructions=[];offsets=[0]
    max_level = max(batches) if batches else 0
    for level in range(1, max_level + 1):
        for ident in batches[level]:
            a,b,mul=operations[ident]
            if avail:target=heapq.heappop(avail)
            else:target=slot_count;slot_count+=1
            slots[ident]=target
            instructions.append((slot(a),slot(b),target,int(mul)))
        offsets.append(len(instructions))
        for ident in free_after[level]:heapq.heappush(avail,slots[ident])
    if slot_count >= 32768:raise ValueError('Too many shared slots for the trimer program')
    return operations, batches, max_level, slots, slot_count, result, instructions, offsets


def schedule(source, nvars, ncoeff):
    """Preserve every ordered binary operation while allocating shared slots by lifetime."""
    _, _, _, slots, slot_count, result, instructions, offsets = _build_schedule(source, nvars, ncoeff)
    result_slot = -result - 1 if result < 0 else slots[result]
    return instructions, offsets, slot_count, result_slot


def reverse_schedule(source, nvars, ncoeff):
    """Build gather-by-target reverse-AD tables reusing compact forward slot lifetimes."""
    operations, batches, max_level, slots, slot_count, result, instructions, offsets = _build_schedule(
        source, nvars, ncoeff
    )

    def orig_slot(arg):
        return -arg - 1 if arg < 0 else slots[arg]

    def is_coeff(arg):
        return arg < -nvars

    def compact_slot(s):
        if s < nvars:
            return s
        if s < nvars + ncoeff:
            raise ValueError('Coefficient slot has no adjoint')
        return s - ncoeff

    # Only intermediate nodes read as an operand of a non-constant multiply need
    # their forward scalar value preserved for the reverse pass.
    needs_save = set()
    for a, b, is_mul in operations:
        if is_mul and not is_coeff(a) and not is_coeff(b):
            if a >= 0:
                needs_save.add(a)
            if b >= 0:
                needs_save.add(b)

    rev_save_slot = []
    save_idx = {}
    next_save = 0
    for level in range(1, max_level + 1):
        for ident in batches[level]:
            if ident in needs_save:
                save_idx[ident] = next_save
                rev_save_slot.append(next_save)
                next_save += 1
            else:
                rev_save_slot.append(0xFFFF)

    if nvars + ncoeff + next_save >= 0xFFFF:
        raise ValueError('Too many saved forward values for uint16_t reverse factor encoding')

    def factor_id(arg):
        if arg < 0:
            return -arg - 1
        return nvars + ncoeff + save_idx[arg]

    # Group reverse edges by target adjoint slot per level so each thread owns
    # a unique target slot (zero atomics, race-free, deterministic FP64 sum).
    rev_level_offsets = [0]
    rev_targets = []
    rev_edge_offsets = []
    rev_edges = []
    for level in range(max_level, 0, -1):
        target_edges = defaultdict(list)
        for ident in batches[level]:
            a, b, is_mul = operations[ident]
            src = compact_slot(slots[ident])
            if not is_coeff(a):
                tgt = compact_slot(orig_slot(a))
                fac = factor_id(b) if is_mul else 0xFFFF
                target_edges[tgt].append((src, fac))
            if not is_coeff(b):
                tgt = compact_slot(orig_slot(b))
                fac = factor_id(a) if is_mul else 0xFFFF
                target_edges[tgt].append((src, fac))
        for tgt in sorted(target_edges.keys()):
            rev_targets.append(tgt)
            rev_edge_offsets.append(len(rev_edges))
            rev_edges.extend(target_edges[tgt])
        rev_level_offsets.append(len(rev_targets))
    rev_edge_offsets.append(len(rev_edges))

    rev_work_slots = slot_count - ncoeff
    rev_output = 0xFFFF if is_coeff(result) else compact_slot(orig_slot(result))
    return (
        instructions,
        offsets,
        slot_count,
        orig_slot(result),
        rev_work_slots,
        next_save,
        rev_output,
        rev_save_slot,
        rev_level_offsets,
        rev_targets,
        rev_edge_offsets,
        rev_edges,
    )


def cuda_program(source, name, nvars, ncoeff):
    (
        code,
        offsets,
        slots,
        result,
        rev_work_slots,
        rev_saved_slots,
        rev_output,
        rev_save_slot,
        rev_level_offsets,
        rev_targets,
        rev_edge_offsets,
        rev_edges,
    ) = reverse_schedule(source, nvars, ncoeff)
    save_items = rev_save_slot if rev_save_slot else [0xFFFF]
    target_items = rev_targets if rev_targets else [0]
    edge_items = rev_edges if rev_edges else [(0, 0xFFFF)]
    return '\n'.join([
        'namespace '+name+' {',
        'constexpr int slots = '+str(slots)+', output = '+str(result)+', levels = '+str(len(offsets)-1)+';',
        '__device__ __constant__ int offsets[] = {'+','.join(map(str,offsets))+'};',
        '__device__ const ushort4 ops[] = {'+ ',\n'.join('{%d,%d,%d,%d}'%i for i in code)+'};',
        '#ifdef RASPA_TRIMER_REVERSE_AD',
        f'constexpr int rev_nvars = {nvars}, rev_ncoeff = {ncoeff}, rev_work_slots = {rev_work_slots}, '
        f'rev_saved_slots = {rev_saved_slots}, rev_output = {rev_output};',
        '__device__ __constant__ int rev_level_offsets[] = {'+','.join(map(str,rev_level_offsets))+'};',
        '__device__ const unsigned short rev_save_slot[] = {'+','.join(map(str,save_items))+'};',
        '__device__ const unsigned short rev_targets[] = {'+','.join(map(str,target_items))+'};',
        '__device__ const int rev_edge_offsets[] = {'+','.join(map(str,rev_edge_offsets))+'};',
        '__device__ const ushort2 rev_edges[] = {'+',\n'.join('{%d,%d}'%e for e in edge_items)+'};',
        '#endif',
        '}'])
