# CE 321 Project 4: Plane Frame Stiffness Method

This repository holds the Python code for Project 4 and an automatic grader. Every time you push, GitHub tests your code and grades your answers. The results show under the repository's **Actions** tab.

The GitHub score is feedback only. Your final grade comes from the files you submit on Learning Suite, as listed in the project description.

## What to do

1. **Complete the code.** Fill in `LocalStiffnessAssemblyFrame` in `Assembly_Frame.py`. It returns the 6x6 stiffness matrix of a frame element in global coordinates. Don't change the other Python files, and don't add imports to `Assembly_Frame.py`: the grader can load only `math`, `numpy` and `sys`, so a file that imports anything else (such as `matplotlib`) scores 0 for Tasks 5 and 7.
2. **Add your CSV files.** Save the central frame with its loads in the `csvs` folder, with exactly these names:
   - `csvs/Central_Pillar_No_Wind.csv` (Task 3)
   - `csvs/Central_Pillar_With_Wind.csv` (Task 4)

   Start from `csvs/CE_321_F26_Central_Pillar.csv`, the file from Task 2. A file with any other name or in another folder is not graded.
3. **Enter your answers.** Type each answer after the `::` on its line in `project_4_submission.txt`. Don't add, remove, or renumber lines.
4. **Commit and push.** Then open the **Actions** tab and the latest run.

## Reading the results

The run has two steps that matter:

- **Test Assembly Software** runs `Assembly_Frame_Testing.py`, which solves `Example_16_18_Intermediate_Loading.csv` with your code. It fails until `LocalStiffnessAssemblyFrame` is complete and correct; the messages say which matrix entries or results are wrong.
- **Grade Project 4 Submission** prints a score for each question and a total out of 55.

Task 7 answers must come from your own code. The grader runs your `Assembly_Frame.py` on your CSV files and checks your answers against those results. Results from other analysis software, such as SAP2000 or Ansys, receive no credit.

## Running the tests on your computer

You should be able to run Main_Frame.py from your own computer successfully. If not, there is a high likelihood that it will not work on GitHub as well.

## Files

| File | Purpose |
|---|---|
| `Assembly_Frame.py` | Element and global stiffness matrices (you complete this) |
| `Main_Frame.py` | Solves a frame from a CSV file |
| `Classes_Frame.py`, `DoFIndexing_Frame.py`, `ImportCSVData_Frame.py`, `SectionMaterialConverter_Frame.py`, `Solver_Frame.py`, `Plotting_Frame.py` | The rest of the frame code |
| `aisc_shapes_database_v16_0.csv`, `Material_Data.csv` | Section and material properties that the code reads; keep them here |
| `Example_16_18_Intermediate_Loading.csv` | The example that `Main_Frame.py` and the tests solve |
| `csvs/` | Your CSV files |
| `project_4_submission.txt` | Your answers |
| `Assembly_Frame_Testing.py` | Unit tests for your code |
| `Project_4_Grader` | The grader |
