import os
import tellurium as te
from ast_extractor import RModelExtractor
from antimony_builder import AntimonyBuilder

def process_r_file_to_sbml(r_file_path, output_dir):
    """
    Parses an R file via AST, converts to Antimony, and attempts to save SBML.
    Returns the generated Antimony string.
    """
    print(f"Processing: {r_file_path}")
    
    # 1. Extract AST
    extractor = RModelExtractor(r_file_path)
    model_data = extractor.extract_all()
    
    # 2. Build Antimony
    builder = AntimonyBuilder(model_data)
    antimony_str = builder.build_string()
    
    # 3. Save Output
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(r_file_path).replace('.R', '')
    
    antimony_path = os.path.join(output_dir, f"{basename}.ant")
    with open(antimony_path, "w") as f:
        f.write(antimony_str)
        
    # Optional: compile with Tellurium to check for validity and save SBML
    # This might fail if the heuristic parser didn't catch every R specific function
    try:
        r = te.loada(antimony_str)
        sbml_path = os.path.join(output_dir, f"{basename}.sbml")
        r.exportToSBML(sbml_path)
        print(f"  -> Successfully generated SBML: {sbml_path}")
    except Exception as e:
        print(f"  -> Tellurium compilation skipped/failed (manual review of .ant needed). Error: {e}")
        
    return antimony_str

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Convert an R PBPK model to Antimony/SBML.")
    parser.add_argument("input_file", help="Path to the .R file")
    parser.add_argument("output_dir", help="Directory to save the .ant and .sbml files")
    args = parser.parse_args()
    
    process_r_file_to_sbml(args.input_file, args.output_dir)
