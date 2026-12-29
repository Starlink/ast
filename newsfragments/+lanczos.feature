Add the AST__LANCZOS scheme to astResample<X>, astRebin<X> and astRebinSeq<X>. It uses the Lanczos kernel, sinc(pi*x).sinc(pi*x/a), and params[1] gives its order.
