This graphical method for **4-Point Coupler Curve Synthesis** uses the **Point Position Reduction** technique. This approach simplifies the synthesis by choosing specific ground pivots that satisfy the geometry for at least two of the four required precision points simultaneously.

---

## **4-Bar Linkage: 4-Point Coupler Curve Synthesis**

### **Initial Parameters**
* **Precision Points ($C_1, C_2, C_3, C_4$):** The specific points in the plane that the coupler point must pass through.
* **Free Choices:** The locations of ground pivots $H_R$ and $H_C$, as well as the lengths $r$ (crank) and $R$ (rocker), are arbitrary within certain geometric constraints.

---

### **Step-by-Step Procedure**

#### **1. Locate the Rocker Ground Pivot ($H_R$)**
* **Identify $C_1$ and $C_3$:** Select two precision points (e.g., $C_1$ and $C_3$).
* **Construct Mid-normal ($c_{13}$):** Draw a line connecting $C_1$ and $C_3$, then construct its perpendicular bisector (mid-normal), labeled $c_{13}$.
* **Choose $H_R$:** You may locate the rocker ground pivot **$H_R$ anywhere** on the mid-normal $c_{13}$. This choice is free.

#### **2. Determine Crank-Coupler Joints ($A_1, A_3$)**
* **Select Rocker Length ($R$):** Choose **any radius $R$** and, with $H_R$ as the center, strike a large arc.
* **Select Crank Length ($r$):** Choose **any radius $r$**. Using $C_1$ and $C_3$ as centers, strike arcs of radius $r$ to intersect the previous arc (radius $R$).
* **Label $A_1$ and $A_3$:** The intersections are the positions of the crank-coupler joint for precision points 1 and 3.
    > **Note:** By construction, $\triangle C_1 A_1 H_R \cong \triangle C_3 A_3 H_R$. This ensures that the distance from the coupler point to the rocker pivot is consistent for these two positions.

#### **3. Locate the Crank Ground Pivot ($H_C$)**
* **Construct Mid-normal ($a_{13}$):** Draw the line segment $A_1 A_3$ and construct its perpendicular bisector, $a_{13}$. This line must pass through $H_R$.
* **Choose $H_C$:** You may locate the crank ground pivot **$H_C$ anywhere** on the mid-normal $a_{13}$. This is your second free choice.
* **Draw Crank Circle:** With $H_C$ as the center, draw a circle passing through $A_1$ and $A_3$. This is the path of the crank-coupler joint ($A$).

#### **4. Find Remaining Crank Positions ($A_2, A_4$)**
* **Locate $A_2$:** With $C_2$ as the center and the chosen radius $r$, strike an arc to cut the crank circle. Label this point $A_2$.
* **Locate $A_4$:** With $C_4$ as the center and radius $r$, strike an arc to cut the crank circle. Label this point $A_4$.

#### **5. Locate the Rocker-Coupler Joint ($B_1$) via Inversion**
To find the final joint $B$ on the coupler triangle, we use kinematic inversion, effectively "fixing" the coupler at position 1 and seeing where the ground pivot $H_R$ moves.
* **Construct Point 2:** Locate a point (labeled **2**) such that $\triangle C_1 A_1 2 \cong \triangle C_2 A_2 H_R$.
* **Construct Point 4:** Locate a point (labeled **4**) such that $\triangle C_1 A_1 4 \cong \triangle C_4 A_4 H_R$.
* **Find $B_1$:** Since the rocker length $B H_R$ is constant, the joint $B_1$ must be equidistant from $H_R$, Point 2, and Point 4.
    * Construct the mid-normals of segments $H_R \text{-} 2$ and $H_R \text{-} 4$.
    * The intersection of these mid-normals is **$B_1$**.

---

### **Summary of Results**
The synthesized four-bar linkage at its first precision position consists of:
1.  **Fixed Link:** The line segment connecting $H_C$ and $H_R$.
2.  **Crank:** The segment $H_C A_1$.
3.  **Rocker:** The segment $H_R B_1$.
4.  **Coupler:** The rigid triangle defined by points $A_1, B_1,$ and $C_1$.