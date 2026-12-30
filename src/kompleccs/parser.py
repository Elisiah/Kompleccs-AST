import re
from dataclasses import dataclass
import sympy as sp
from .ast import *

TOKEN = re.compile(
    r"\s*(?:"
    r"(?P<number>\d+(?:\.\d+)?|\.\d+)"
    r"|(?P<name>[^\W\d]\w*)"
    r"|(?P<op>\*\*|[+⊕*/^(),-])"
    r")",
    re.UNICODE
)


class ParseError(ValueError):
    pass


OPS = {"+":(10,10,Combine),"⊕":(10,10,Combine),"-":(10,11,Subtract),
       "*":(20,21,Multiply),"/":(20,21,Divide),"^":(30,30,Power),"**":(30,30,Power)}


def tokenize(source):
    pos=0
    tokens=[]
    while pos<len(source):
        if not source[pos:].strip():
            break
        m=TOKEN.match(source,pos)
        if not m:
            raise ParseError(f"Unexpected character at column {pos+1}: {source[pos]!r}")
        tokens.append((m.lastgroup,m.group(m.lastgroup),m.start(m.lastgroup)))
        pos=m.end()
    tokens.append(("end","",len(source)))
    return tokens


class Parser:
    def __init__(self, source):
        self.tokens = tokenize(source)
        self.i = 0
        self.combine_counts = []
        self.assumed_association = False

    def group(self):
        self.combine_counts.append(0)
        try:
            return self.expression()
        finally:
            if self.combine_counts.pop() >= 2:
                self.assumed_association = True

    def peek(self):
        return self.tokens[self.i]

    def take(self):
        t=self.peek()
        if t[0]=="end":
            raise ParseError("Unexpected end of expression.")
        self.i+=1
        return t

    def expect(self,value):
        if self.peek()[1]!=value:
            raise ParseError(f"Expected {value!r} at column {self.peek()[2]+1}.")
        return self.take()

    def expression(self,min_bp=0):
        kind,value,pos=self.take()
        if kind=="number":
            left=Literal(sp.Rational(value))
            if self.peek()[0]=="name":
                left=Multiply(left,self.expression(21))
        elif kind=="name":
            if self.peek()[1]=="(":
                self.take()
                args=[]
                if self.peek()[1]!=")":
                    while True:
                        args.append(self.group())
                        if self.peek()[1]!=",":break
                        self.take()
                self.expect(")")
                left=Call(value,tuple(args))
            else:
                left=Name(value)
        elif value=="(":
            left=self.group()
            self.expect(")")
        elif value=="-":
            left=Negate(self.expression(25))
        else:
            raise ParseError(f"Unexpected {value!r} at column {pos+1}.")
        while True:
            if (
                self.peek()[0] == "name"
                and self.tokens[self.i - 1][1] == ")"
                and min_bp <= 20
            ):
                left = Multiply(left, self.expression(21))
                continue

            if self.peek()[1] not in OPS:
                break

            lbp, rbp, node = OPS[self.peek()[1]]
            if lbp<min_bp:break
            self.take()
            if node is Combine:
                self.combine_counts[-1] += 1
            left=node(left,self.expression(rbp))
        return left


@dataclass(frozen=True)
class ParseResult:
    expr: Expr
    assumed_association: bool


def parse_with_info(source):
    p = Parser(source)
    result = p.group()

    if p.peek()[0] != "end":
        raise ParseError(
            f"Unexpected {p.peek()[1]!r}"
            f" at column {p.peek()[2]+1}."
        )

    return ParseResult(result, p.assumed_association)


def parse(source):
    return parse_with_info(source).expr
