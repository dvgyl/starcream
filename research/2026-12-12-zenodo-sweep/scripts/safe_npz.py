"""Read numpy .npz archives that store pickled objects, without executing pickle.

numpy.load(..., allow_pickle=False) refuses object arrays. This module walks the
pickle opcode stream with pickletools.genops and interprets a small, closed set
of opcodes as plain data. It never imports or calls a pickled global. Only four
global names are accepted: numpy.core.multiarray._reconstruct, numpy.ndarray,
numpy.dtype and numpy.core.multiarray.scalar. Any other global stops the read.
Numeric buffers are decoded with numpy.frombuffer and their stored dtype,
shape and fortran_order.
"""
import ast
import io
import pickletools
import zipfile

import numpy as np

ALLOWED = {
    ("numpy.core.multiarray", "_reconstruct"): "_reconstruct",
    ("numpy._core.multiarray", "_reconstruct"): "_reconstruct",
    ("numpy", "ndarray"): "ndarray",
    ("numpy", "dtype"): "dtype",
    ("numpy.core.multiarray", "scalar"): "scalar",
    ("numpy._core.multiarray", "scalar"): "scalar",
}


class Call:
    def __init__(self, func, args):
        self.func, self.args, self.state = func, args, None


class Mark:
    pass


def _global(module, name):
    key = (module, name)
    if key not in ALLOWED:
        raise ValueError("refused global %s.%s" % key)
    return ("GLOBAL", ALLOWED[key])


def _stream(data):
    """Return the object tree of one pickle stream as plain Python data."""
    stack, memo = [], {}
    for op, arg, _pos in pickletools.genops(data):
        n = op.name
        if n in ("PROTO", "FRAME"):
            continue
        if n == "STOP":
            break
        if n == "MARK":
            stack.append(Mark())
        elif n in ("GLOBAL",):
            module, name = arg.split(" ", 1)
            stack.append(_global(module, name))
        elif n == "STACK_GLOBAL":
            name = stack.pop()
            module = stack.pop()
            stack.append(_global(module, name))
        elif n in ("BINPUT", "LONG_BINPUT", "PUT"):
            memo[arg] = stack[-1]
        elif n == "MEMOIZE":
            memo[len(memo)] = stack[-1]
        elif n in ("BINGET", "LONG_BINGET", "GET"):
            stack.append(memo[arg])
        elif n in ("BININT", "BININT1", "BININT2", "LONG1", "LONG4", "INT", "LONG"):
            stack.append(int(arg) if not isinstance(arg, bool) else arg)
        elif n in ("BINFLOAT", "FLOAT"):
            stack.append(float(arg))
        elif n in ("SHORT_BINUNICODE", "BINUNICODE", "BINUNICODE8", "UNICODE"):
            stack.append(str(arg))
        elif n in ("SHORT_BINSTRING", "BINSTRING", "STRING"):
            stack.append(arg if isinstance(arg, str) else arg)
        elif n in ("SHORT_BINBYTES", "BINBYTES", "BINBYTES8"):
            stack.append(bytes(arg))
        elif n == "NONE":
            stack.append(None)
        elif n == "NEWTRUE":
            stack.append(True)
        elif n == "NEWFALSE":
            stack.append(False)
        elif n == "EMPTY_TUPLE":
            stack.append(())
        elif n == "TUPLE1":
            stack[-1:] = [tuple(stack[-1:])]
        elif n == "TUPLE2":
            stack[-2:] = [tuple(stack[-2:])]
        elif n == "TUPLE3":
            stack[-3:] = [tuple(stack[-3:])]
        elif n in ("TUPLE", "LIST", "DICT"):
            k = max(i for i, v in enumerate(stack) if isinstance(v, Mark))
            items = stack[k + 1:]
            del stack[k:]
            if n == "TUPLE":
                stack.append(tuple(items))
            elif n == "LIST":
                stack.append(list(items))
            else:
                stack.append(dict(zip(items[::2], items[1::2])))
        elif n == "EMPTY_LIST":
            stack.append([])
        elif n == "EMPTY_DICT":
            stack.append({})
        elif n == "APPEND":
            v = stack.pop()
            stack[-1].append(v)
        elif n == "APPENDS":
            k = max(i for i, v in enumerate(stack) if isinstance(v, Mark))
            items = stack[k + 1:]
            del stack[k:]
            stack[-1].extend(items)
        elif n == "SETITEM":
            v = stack.pop()
            key = stack.pop()
            stack[-1][key] = v
        elif n == "SETITEMS":
            k = max(i for i, v in enumerate(stack) if isinstance(v, Mark))
            items = stack[k + 1:]
            del stack[k:]
            for key, v in zip(items[::2], items[1::2]):
                stack[-1][key] = v
        elif n == "REDUCE":
            args = stack.pop()
            func = stack.pop()
            if not (isinstance(func, tuple) and func[:1] == ("GLOBAL",)):
                raise ValueError("REDUCE on a non-global")
            stack.append(Call(func[1], args))
        elif n == "BUILD":
            state = stack.pop()
            if not isinstance(stack[-1], Call):
                raise ValueError("BUILD on a non-call")
            stack[-1].state = state
        else:
            raise ValueError("refused opcode " + n)
    if len(stack) != 1:
        raise ValueError("unbalanced pickle stack")
    return _materialise(stack[0])


def _dtype(call):
    if call.func != "dtype":
        raise ValueError("expected dtype")
    code = call.args[0]
    if call.state is not None and len(call.state) > 1 and call.state[1] in "<>":
        code = call.state[1] + code if code[0] not in "<>|=" else code
    return np.dtype(code)


def _materialise(v):
    if isinstance(v, Call):
        if v.func == "_reconstruct":
            version, shape, dt, fortran, raw = v.state
            dt = _dtype(dt)
            if dt.kind == "O":
                # An object array stores its items as a pickled list, not a buffer.
                if tuple(shape) != () or not isinstance(raw, list) or len(raw) != 1:
                    raise ValueError("object array other than a 0-d wrapper")
                return _materialise(raw[0])
            arr = np.frombuffer(raw, dtype=dt).copy()
            return arr.reshape(shape, order="F" if fortran else "C")
        if v.func == "scalar":
            dt = _dtype(v.args[0])
            return np.frombuffer(v.args[1], dtype=dt)[0]
        if v.func == "dtype":
            return _dtype(v)
        raise ValueError("unexpected call " + v.func)
    if isinstance(v, dict):
        return {k: _materialise(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_materialise(x) for x in v]
    if isinstance(v, tuple):
        return tuple(_materialise(x) for x in v)
    return v


def _npy(raw):
    f = io.BytesIO(raw)
    if f.read(6) != b"\x93NUMPY":
        raise ValueError("not an npy member")
    major = f.read(2)[0]
    hlen = int.from_bytes(f.read(2 if major == 1 else 4), "little")
    header = ast.literal_eval(f.read(hlen).decode("latin1"))
    body = f.read()
    dt = np.dtype(header["descr"]) if header["descr"] != "|O" else None
    if dt is not None:
        arr = np.frombuffer(body, dtype=dt).copy()
        return arr.reshape(header["shape"], order="F" if header["fortran_order"] else "C")
    if header["shape"] != ():
        raise ValueError("object array with shape " + str(header["shape"]))
    return _stream(body)


def load(path):
    """Return {member name: value} for an .npz file, without pickle execution."""
    out = {}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            key = name[:-4] if name.endswith(".npy") else name
            out[key] = _npy(z.read(name))
    return out
