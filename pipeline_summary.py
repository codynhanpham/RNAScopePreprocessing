import nbformat
import ast

nb = nbformat.read(rf"notebooks\imapose2vizgen\_template_scratch_imapose2vizgen.ipynb", as_version=4)

summary = nb.cells[-1].outputs
# Get the last display_data message
summary = [output for output in summary if output.output_type == "display_data"][-1]
summary =summary.data["text/plain"]
data = ast.literal_eval(summary)

print(data['schema_version'])