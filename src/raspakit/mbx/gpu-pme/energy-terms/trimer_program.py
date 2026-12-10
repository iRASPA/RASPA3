"""Compile the pinned MBX energy expression into a dependency-level FP64 program."""
import ast
import heapq
from collections import defaultdict

def schedule(source, nvars, ncoeff):
    """Preserve every ordered binary operation while allocating shared slots by lifetime."""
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
    for level in range(1,max(batches)+1):
        for ident in batches[level]:
            a,b,mul=operations[ident]
            if avail:target=heapq.heappop(avail)
            else:target=slot_count;slot_count+=1
            slots[ident]=target
            instructions.append((slot(a),slot(b),target,int(mul)))
        offsets.append(len(instructions))
        for ident in free_after[level]:heapq.heappush(avail,slots[ident])
    if slot_count >= 32768:raise ValueError('Too many shared slots for the trimer program')
    return instructions,offsets,slot_count,slot(result)

def cuda_program(source, name, nvars, ncoeff):
    code,offsets,slots,result=schedule(source, nvars, ncoeff)
    return '\n'.join([
        'namespace '+name+' {',
        'constexpr int slots = '+str(slots)+', output = '+str(result)+', levels = '+str(len(offsets)-1)+';',
        '__device__ __constant__ int offsets[] = {'+','.join(map(str,offsets))+'};',
        '__device__ const ushort4 ops[] = {'+ ',\n'.join('{%d,%d,%d,%d}'%i for i in code)+'};',
        '}'])
