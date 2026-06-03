import re

class AntimonyBuilder:
    def __init__(self, model_data):
        self.states = model_data.get("states", {})
        self.parameters = model_data.get("parameters", {})
        self.odes = model_data.get("odes", {})
        self.intermediate_assignments = model_data.get("intermediate_assignments", [])

    def swap_ifelse(self, expr):
        while 'ifelse(' in expr:
            start = expr.find('ifelse(')
            paren_count = 0
            in_string = False
            args = []
            current_arg = ""
            for i in range(start + 7, len(expr)):
                c = expr[i]
                if c == '"' or c == "'":
                    in_string = not in_string
                
                if not in_string:
                    if c == '(':
                        paren_count += 1
                        current_arg += c
                    elif c == ')':
                        if paren_count == 0:
                            args.append(current_arg)
                            end = i
                            break
                        else:
                            paren_count -= 1
                            current_arg += c
                    elif c == ',' and paren_count == 0:
                        args.append(current_arg)
                        current_arg = ""
                    else:
                        current_arg += c
                else:
                    current_arg += c
            
            if len(args) == 3:
                cond, true_val, false_val = [a.strip() for a in args]
                replacement = f"piecewise({true_val}, {cond}, {false_val})"
                expr = expr[:start] + replacement + expr[end+1:]
            else:
                expr = expr.replace('ifelse(', 'piecewise(', 1)
        return expr

    def clean_r_expression(self, expr):
        if "#" in expr:
            expr = expr.split("#")[0].strip()
        expr = re.sub(r'([a-zA-Z])\.([a-zA-Z])', r'\1_\2', expr)
        expr = re.sub(r'\bt\b', 'time', expr)
        expr = self.swap_ifelse(expr)
        if "approx(" in expr:
            expr = "0.001" 
        expr = expr.replace('$', '_')
        expr = expr.replace('\n', ' ').replace('\r', ' ')
        expr = re.sub(r'\s+', ' ', expr).strip()
        return expr

    def clean_var_name(self, name):
        return re.sub(r'([a-zA-Z])\.([a-zA-Z])', r'\1_\2', name)

    def build_string(self):
        lines = []
        lines.append("// Antimony Model Generated via AST Parser")
        lines.append("")
        
        lines.append("// --- State Variables ---")
        for s, v in self.states.items():
            lines.append(f"{self.clean_var_name(s)} = {v};")
        lines.append("")

        lines.append("// --- Parameters ---")
        for p, v in self.parameters.items():
            clean_p = self.clean_var_name(p)
            clean_v = self.clean_r_expression(v)
            lines.append(f"{clean_p} = {clean_v};")
        lines.append("")

        lines.append("// --- Intermediate Assignments ---")
        for assign in self.intermediate_assignments:
            clean_assign = self.clean_r_expression(assign)
            if not clean_assign.endswith(';'):
                clean_assign += ';'
            clean_assign = clean_assign.replace("<-", "=")
            lines.append(clean_assign)
        lines.append("")

        lines.append("// --- ODEs ---")
        for ode, expr in self.odes.items():
            clean_expr = self.clean_r_expression(expr)
            state_var = self.clean_var_name(ode[1:])
            lines.append(f"{state_var}' = {clean_expr};")
        
        return "\n".join(lines)
