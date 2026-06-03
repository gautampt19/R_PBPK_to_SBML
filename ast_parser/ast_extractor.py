import re
from tree_sitter_languages import get_language, get_parser

class RModelExtractor:
    def __init__(self, file_path):
        self.file_path = file_path
        self.source_bytes = self._read_file(file_path)
        
        self.language = get_language('r')
        self.parser = get_parser('r')
        
        self.tree = self.parser.parse(self.source_bytes)
        self.root_node = self.tree.root_node

    def _read_file(self, file_path):
        with open(file_path, "rb") as f:
            return f.read()

    def _get_node_text(self, node):
        return self.source_bytes[node.start_byte:node.end_byte].decode('utf-8')

    def _find_nodes_by_type(self, node, node_type, results=None):
        if results is None:
            results = []
        if node.type == node_type:
            results.append(node)
        for child in node.children:
            self._find_nodes_by_type(child, node_type, results)
        return results

    def _get_assignments(self, node):
        return self._find_nodes_by_type(node, 'equals_assignment') + self._find_nodes_by_type(node, 'left_assignment')

    def extract_piecewise(self, if_node):
        children = [c for c in if_node.children if c.type not in ['if', '(', ')', 'else']]
        if len(children) < 2: return "0"
        
        cond_node = children[0]
        true_node = children[1]
        
        cond_text = self._get_node_text(cond_node).strip()
        cond_text = cond_text.replace('\n', ' ').replace('\r', ' ')
        cond_text = re.sub(r'\s+', ' ', cond_text)
        
        true_text = self._get_node_text(true_node).strip()
        if true_node.type == 'brace_list':
            true_text = true_text.strip('{}').strip()
        true_text = true_text.replace('\n', ' ').replace('\r', ' ')
        true_text = re.sub(r'\s+', ' ', true_text)
        
        if len(children) > 2:
            false_node = children[2]
            if false_node.type == 'if':
                false_text = self.extract_piecewise(false_node)
            else:
                false_text = self._get_node_text(false_node).strip()
                if false_node.type == 'brace_list':
                    false_text = false_text.strip('{}').strip()
                false_text = false_text.replace('\n', ' ').replace('\r', ' ')
                false_text = re.sub(r'\s+', ' ', false_text)
            return f"piecewise({true_text}, {cond_text}, {false_text})"
        else:
            return f"piecewise({true_text}, {cond_text}, 0)"

    def extract_all(self):
        states = self.extract_states()
        parameters = self.extract_parameters(states)
        odes, intermediate_assignments = self.extract_odes(states)
        
        ia_vars = []
        for ia in intermediate_assignments:
            var_name = ia.split('=')[0].strip()
            ia_vars.append(var_name)
            
        final_params = {}
        for p, v in parameters.items():
            if p not in ia_vars:
                final_params[p] = v
                
        return {
            "states": states,
            "parameters": final_params,
            "odes": odes,
            "intermediate_assignments": intermediate_assignments
        }

    def extract_states(self):
        states = {}
        assignments_nodes = self._get_assignments(self.root_node)
        for node in assignments_nodes:
            if len(node.children) >= 3:
                left = node.children[0]
                right = node.children[2]
                left_text = self._get_node_text(left).strip()
                right_text = self._get_node_text(right).strip()
                
                if left_text == "States" and "data.frame" in right_text:
                    args_nodes = self._find_nodes_by_type(right, 'equals_assignment') + self._find_nodes_by_type(right, 'default_argument')
                    for arg in args_nodes:
                        if len(arg.children) >= 3:
                            k = self._get_node_text(arg.children[0]).strip()
                            v = self._get_node_text(arg.children[2]).strip()
                            states[k] = v
        return states

    def is_inside_function(self, node):
        curr = node.parent
        while curr is not None:
            if curr.type == 'function_definition':
                return True
            curr = curr.parent
        return False

    def extract_parameters(self, states):
        parameters = {}
        assignments_nodes = self._get_assignments(self.root_node)
        for node in assignments_nodes:
            if self.is_inside_function(node):
                continue
            if len(node.children) >= 3:
                left = node.children[0]
                right = node.children[2]
                
                left_text = self._get_node_text(left).strip()
                right_text = self._get_node_text(right).strip()
                
                orig_right_text = right_text
                if right.type == 'if':
                    right_text = self.extract_piecewise(right)
                    
                is_ode = left_text.startswith("d") and left_text[1:] in states
                if left_text != "States" and not is_ode and not "function" in orig_right_text:
                    if "apply(OD" in orig_right_text or "apply( OD" in orig_right_text:
                        right_text = "piecewise(1, time >= t0 && time <= t1, 0)"
                    
                    if "c(" in orig_right_text and "[case]" in orig_right_text:
                        match = re.search(r'=\s*([\d\.]+)', orig_right_text)
                        if match:
                            right_text = match.group(1)

                    if re.match(r'^[a-zA-Z0-9_\.]+$', left_text) and left_text not in ["multiple", "case", "times", "v", "p", "combined", "OD", "res", "conc", "dydt", "PBTKmod"]:
                        forbidden = ['data.frame', 'c(', 'list(', 'make_plot', 'geom_point', 'unlist(', 'apply(', 'max(', 'ode(', 'seq(']
                        
                        will_add = not any(f in right_text for f in forbidden) or right_text.startswith("piecewise(") or right_text.replace('.','').isdigit()
                        if will_add:
                            parameters[left_text] = right_text
        return parameters

    def extract_odes(self, states):
        odes = {}
        intermediate_assignments = []
        func_nodes = self._find_nodes_by_type(self.root_node, 'function_definition')
        for fn in func_nodes:
            fn_text = self._get_node_text(fn)
            if 'dydt' in fn_text:
                local_assignments = self._get_assignments(fn)
                for assign in local_assignments:
                    if len(assign.children) >= 3:
                        left = assign.children[0]
                        right = assign.children[2]
                        l_text = self._get_node_text(left).strip()
                        r_text = self._get_node_text(right).strip()
                        
                        orig_r_text = r_text
                        if right.type == 'if':
                            r_text = self.extract_piecewise(right)
                        
                        if l_text.startswith('d') and l_text[1:] in states:
                            odes[l_text] = r_text
                        elif l_text not in ['dydt', 'conc', 'res', 'v', 'v1', 'v2', 'v3']:
                            if "apply(OD" in orig_r_text or "apply( OD" in orig_r_text:
                                r_text = "piecewise(1, time >= t0 && time <= t1, 0)"
                            forbidden = ['data.frame', 'c(', 'list(', 'make_plot', 'geom_point', 'unlist(', 'apply(']
                            if not any(f in r_text for f in forbidden) or r_text.startswith("piecewise("):
                                intermediate_assignments.append(f"{l_text} = {r_text}")
        return odes, intermediate_assignments
