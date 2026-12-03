// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
//
// Use of this source code is governed by a BSD-style license that can be found
// in the LICENSE file at the top level of the distribution and at
// http://projectchrono.org/license-chrono.txt.
//
// =============================================================================
// Authors: Alessandro Tasora
// =============================================================================

#ifndef CHMODALASSEMBLY_H
#define CHMODALASSEMBLY_H

#include <complex>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "chrono/core/ChTimer.h"
#include "chrono/physics/ChAssembly.h"
#include "chrono/solver/ChVariablesGeneric.h"

#ifdef CHRONO_FEA
    #include "chrono/fea/ChMesh.h"
#endif

#include "chrono_modal/ChApiModal.h"
#include "chrono_modal/ChModalDamping.h"
#include "chrono_modal/ChModalSolverUndamped.h"
#include "chrono_modal/ChModalSolverDamped.h"

namespace chrono {
namespace modal {

/// @addtogroup modal
/// @{

/// Class for assemblies of items, for example ChBody, ChLink, ChMesh, etc.
/// This supports component mode synthesis (CMS) to do substructuring, hence an assembly becomes a "modal body"
/// where many "internal" DOFs of finite elements will be reduced to a few modal coordinates that are superimposed
/// to the motion of a floating frame (for small deflections). Some nodes can be selected as "boundary nodes"
/// to allow connecting this modal assembly to external joints and forces.
///
/// Supported items:
///
/// The modal reduction (and the simulation of the reduced assembly) assumes that the velocity-level coordinates of
/// every boundary and internal item come in groups of 6: 3 translational coordinates (expressed in the absolute frame)
/// followed by 3 rotational coordinates (expressed in the local frame of the item). This holds for:
/// - rigid bodies (ChBody and derived classes);
/// - FEA meshes with ChNodeFEAxyzrot nodes only (e.g., Euler, IGA, or Tapered Timoshenko beams; Reissner shells);
/// - links and other items without states of their own (e.g., ChLinkMate, ChLinkLock joints, loads).
///
/// Items with a different layout of velocity-level coordinates are *not* supported in a modal reduction, neither as
/// boundary nor as internal items. These include FEA meshes with ChNodeFEAxyz nodes (3 coordinates), ChNodeFEAxyzD,
/// ChNodeFEAxyzDD, or ChNodeFEAxyzDDD nodes (ANCF cables, beams, and shells), ChNodeFEAxyzP or ChNodeFEAcurv nodes,
/// shafts (ChShaft), and links with internal states (e.g., motors with internal shafts). Such items are not detected
/// and lead to incorrect results.
///
/// These restrictions do not apply to the modal analysis of an assembly in its full (unreduced) state.
///
/// =============================================================================
/// The development of this modal reduction procedure was inspired by the research paper:
/// Sonneville, V., Scapolan, M., Shan, M. et al. Modal reduction procedures for flexible multibody dynamics. Multibody
/// Syst Dyn 51, 377–418 (2021).

class ChApiModal ChModalAssembly : public ChAssembly {
  public:
    ChModalAssembly();
    ChModalAssembly(const ChModalAssembly& other);
    ~ChModalAssembly();

    /// "Virtual" copy constructor (covariant return type).
    virtual ChModalAssembly* Clone() const override { return new ChModalAssembly(*this); }

    /// Assignment operator for ChModalAssembly.
    ChModalAssembly& operator=(ChModalAssembly other);

    /// Modal reduction methods.
    enum class ReductionType {
        HERTING,       ///< free-free modes are used as the modal basis, more suitable for subsystems with free boundary
                       ///< conditions, such as helicopter blades or wind turbine blades.
        CRAIG_BAMPTON  ///< clamped-clamped modes are used as the modal basis.
    };

    /// Set the type of modal reduction to be used.
    void SetReductionType(ReductionType type) { m_modal_reduction_type = type; }

    /// Get the type of modal reduction used.
    ReductionType GetReductionType() const { return m_modal_reduction_type; }

    ///// Compute the damped modes for the entire modal assembly.
    ///// Expect complex eigenvalues/eigenvectors if damping is used.
    ///// Later you can fetch results via GetEigenVectors(), GetUndampedFrequencies(),
    ///// GetDampingRatios() etc. Usually done for the assembly in full state, not available in reduced
    ///// state.
    // bool ComputeModesDamped(const ChModalSolverUndamped& modal_solver);

    /// Perform modal reduction on this modal assembly, from the current "full" ("boundary"+"internal") assembly.
    /// - An undamped modal analysis will be done on the full assembly, followed by a modal reduction transformation.
    /// - The "boundary" nodes will be retained.
    /// - The "internal" nodes will be replaced by n_modes modal coordinates.
    template <typename EigensolverType>
    void DoModalReduction(const ChModalSolverUndamped<EigensolverType>& modal_solver, const ChModalDamping& damping_model = ChModalDampingNone());

    /// Perform modal reduction on this modal assembly that contains only the "boundary" nodes, whereas
    /// the "internal" nodes have been modeled only in an external FEA software with the
    /// full ("boundary"+"internal") modes.
    /// - with an external FEA software, the full assembly is modeled with "boundary"+"internal" nodes.
    /// - with an external FEA software, the M mass matrix and the K stiffness matrix are saved to disk.
    /// - in Chrono, M and K and the Cq constraint Jacobian (if any) are loaded from disk and stored in ChSparseMatrix
    /// objects.
    /// - in Chrono, only boundary nodes are added to a ChModalAssembly.
    /// - in Chrono, call this function passing such M, K, and Cq matrices: a modal analysis will be done on K and M.
    /// Note that the size of M (and K) must be larger than the number of boundary coordinates at the velocity level.
    template <typename EigensolverType>
    void DoModalReduction(ChSparseMatrix& full_M,                                      ///< mass matrix of the full assembly (boundary+internal)
                          ChSparseMatrix& full_K,                                      ///< stiffness matrix of the full assembly (boundary+internal)
                          ChSparseMatrix& full_Cq,                                     ///< constraint Jacobian matrix of the full assembly (boundary+internal)
                          const ChModalSolverUndamped<EigensolverType>& modal_solver,  ///< settings for the modal analysis, such as the number of modes to extract
                          const ChModalDamping& damping_model = ChModalDampingNone()   ///< damping model
    );

    /// Set a new linear solver to use for the K_IIc^{-1} computation.
    void SetModalSolver(std::shared_ptr<ChDirectSolverLS> newsolver);

    /// Return the internal linear solver used for the K_IIc^{-1} computation.
    std::shared_ptr<ChDirectSolverLS> GetModalSolver() const;

    /// Get the floating frame F of the reduced modal assembly.
    ChFrameMoving<> GetFloatingFrameOfReference() const { return floating_frame_F; }

    /// Get the residual of constraint equations on the floating frame F.
    /// The configuration of the floating frame F is determined by the six constraint equations using a Newton-Raphson
    /// iteration. The residual of constraint equations is an indicator to check the convergence of the modal method.
    const ChVectorDynamic<>& GetConstraintsResidualF() const { return m_res_CF; }

    /// Set verbose output.
    void SetVerbose(bool verbose) { m_verbose = verbose; }

    /// Set whether the static correction is used. By default, it is false.
    /// When some external forces are imposed on the internal bodies and nodes, the static correction is important to
    /// obtain a reasonable accuracy of the elastic deformation and internal forces of finite elements, and of the
    /// reaction forces of constraints in the modal assembly. In this case, it is strongly recommended to set it to true.
    /// Note: the static correction can only be enabled if the internal nodes are updated (see SetInternalNodesUpdate).
    /// Therefore, SetInternalNodesUpdate(true) must be called before SetUseStaticCorrection(true).
    void SetUseStaticCorrection(bool flag);

    /// Return true if the static correction is used.
    bool IsUsingStaticCorrection() const { return m_num_coords_static_correction > 0; }

    /// Set whether a linear assumption is used for the inertial forces and the resulting inertial damping matrix.
    /// A rigorous mathematical manipulation can be employed to derive the inertial forces and the resulting inertial
    /// damping matrix, or a linear assumption can be applied to obtain quite concise expressions.
    ///  - true: default option, the linear assumption is used.
    ///  - false: the rigorous derivation is used (for internal testing only).
    void SetUseLinearInertialTerm(bool flag) { m_use_linear_inertial_term = flag; }

    ///// For displaying modes, you can use the following function. It sets the state of this modal assembly
    ///// (both boundary and internal items) using the n-th eigenvector multiplied by an "amplitude" factor *
    /// sin(phase).
    ///// If you increment the phase during an animation, you will see the n-th mode oscillating on the screen.
    ///// The modal shapes are animated based on the initial full state of the modal assembly.
    ///// It works only in full state.
    // void UpdateFullStateWithModeOverlay(unsigned int n_mode, double phase, double amplitude);

    /// Update the state of the internal nodes.
    /// Works only in the modal reduced state. It sets the state of the internal nodes of this modal assembly using the
    /// current state of the modal coordinates q given the computed eigenvectors: s = V * q, then it overlays s to the
    /// state snapshot x0 stored the last time a modal reduction was performed. This is not necessary, but useful during
    /// animations; in fact, the internal nodes would be completely neglected if internal node updates are disabled
    /// (see SetInternalNodesUpdate), but calling this function updates their changing positions for visualization,
    /// stress recovery, etc.
    void UpdateInternalState(UpdateFlags update_flags);

    /// Reset the state of this modal assembly (both boundary and internal items) to the state snapshot in the initial
    /// configuration.
    void SetFullStateReset();

    /// Optimization flag. When in modal reduced mode, during simulations the internal (discarded)
    /// nodes are updated anyway by superposition of modal shapes etc., for visualization or post-processing purposes.
    /// For better performance, if there is no interest in visualization/post-processing, this can be disabled by
    /// setting it to false. Disabling internal node updates also disables the static correction (see
    /// SetUseStaticCorrection).
    void SetInternalNodesUpdate(bool flag);

    /// Optimization flag, only meaningful if the internal nodes update is enabled (see SetInternalNodesUpdate).
    /// By default (false), the internal nodes are updated at every call to Update(), i.e. several times per time step,
    /// and this costs about as much as updating the full model (all the internal elements are updated).
    /// If set to true, Update() does not update the internal nodes any more: call UpdateInternalState() explicitly
    /// whenever the state of the internal nodes is needed (output, visualization, stress recovery, ...).
    /// NOTE: in this mode the internal items keep a stale state between calls to UpdateInternalState(). The dynamics of
    /// the reduced assembly is not affected, unless the loads applied on the internal items depend on the state of
    /// those items (e.g. forces expressed in the local frame of an internal body): in such case, do not use this mode.
    void SetInternalNodesUpdateOnDemand(bool flag) { m_internal_nodes_on_demand = flag; }

    /// Return true if the update of the internal nodes is done only on demand (see SetInternalNodesUpdateOnDemand).
    bool GetInternalNodesUpdateOnDemand() const { return m_internal_nodes_on_demand; }

    /// If true, this modal assembly will automatically add a gravity load
    /// to all contained boundary and internal bodies/nodes (that support gravity) in the modal reduced state using the
    /// gravitational acceleration from the ChSystem.
    ///  - In modal reduced state, this flag will overwrite mesh->SetAutomaticGravity() for both boundary and internal
    /// meshes.
    ///  - In full state, this flag has no effect, and mesh->SetAutomaticGravity() is used for both boundary and
    /// internal meshes.
    /// It is recommended to use the same boolean value to ensure a consistent setting in both full and reduced state,
    /// for example:
    ///  - modal_assembly->SetModalAutomaticGravity(USE_GRAVITY);
    ///  - mesh_internal->SetAutomaticGravity(USE_GRAVITY);
    ///  - mesh_boundary->SetAutomaticGravity(USE_GRAVITY);
    void SetModalAutomaticGravity(bool gravity) { m_modal_automatic_gravity = gravity; }

    /// Return true if this modal assembly automatically adds a gravity load to all contained boundary and internal
    /// bodies/nodes in the modal reduced state.
    bool GetModalAutomaticGravity() const { return m_modal_automatic_gravity; }

    /// Get the modal mass matrix.
    const ChMatrixDynamic<>& GetModalMassMatrix() const { return this->modal_M; }

    /// Get the modal stiffness matrix.
    const ChMatrixDynamic<>& GetModalStiffnessMatrix() const { return this->modal_K; }

    /// Get the modal damping matrix.
    const ChMatrixDynamic<>& GetModalDampingMatrix() const { return this->modal_R; }

    /// Get the modal reduction transformation matrix 'Psi'.
    /// 'Psi' as in v_full = Psi * v_reduced,
    /// also {v_boundary; v_internal} = Psi * {v_boundary; v_modes}.
    /// Hence Psi contains the "static modes", the selected "dynamic modes" and the "static correction mode", as
    /// Psi  = [ I               0               0               ]
    ///        [ Psi_S           Psi_D           Psi_Cor         ]
    ///        [ Psi_S_LambdaI   Psi_D_LambdaI   Psi_Cor_LambdaI ]
    /// where Psi_D is the matrix of the selected eigenvectors after DoModalReduction(), Psi_Cor is the static
    /// correction mode which depends on the external forces imposed on the internal bodies and nodes.
    const ChMatrixDynamic<>& GetModalReductionMatrix() const { return this->Psi; }

    /// Get the modal eigenvectors, if previously computed.
    /// These are the eigenvectors of the original assembly with applied boundary conditions, depending on reduction
    /// type. They are computed by DoModalReduction(), but invalidated (cleared) once the reduction is complete, since
    /// they do not correspond to the reduced assembly.
    //// TODO: consider obsoleting since it is practically useless.
    const ChMatrixDynamic<std::complex<double>>& GetEigenVectors() const { return this->m_modal_eigvect; }

    /// Get the modal eigenvalues, if previously computed.
    /// These are the eigenvalues of the original assembly with applied boundary conditions, depending on reduction
    /// type. They are computed by DoModalReduction(), but invalidated (cleared) once the reduction is complete, since
    /// they do not correspond to the reduced assembly.
    //// TODO: consider obsoleting since it is practically useless.
    const ChVectorDynamic<std::complex<double>>& GetEigenValues() const { return this->m_modal_eigvals; }

    /// Get a vector of (undamped) modal natural frequencies [Hz], if previously computed.
    /// These are the frequencies of the original assembly with applied boundary conditions, depending on reduction
    /// type. They are computed by DoModalReduction(), but invalidated (cleared) once the reduction is complete, since
    /// they do not correspond to the reduced assembly.
    //// TODO: consider obsoleting since it is practically useless.
    const ChVectorDynamic<double>& GetUndampedFrequencies() const { return this->m_modal_freq; }

    /// Get a vector of modal damping ratios = damping/critical_damping, if previously computed.
    /// Note that these are currently not computed by DoModalReduction().
    //// TODO: consider obsoleting since it is practically useless.
    const ChVectorDynamic<double>& GetDampingRatios() const { return this->m_modal_damping_ratios; }

    /// Get the full state of the modal assembly in the deformed configuration.
    const ChVectorDynamic<>& GetDeformedState() const { return this->m_full_state_x; }

    /// Get the initial full state of the modal assembly before the modal reduction.
    const ChVectorDynamic<>& GetInitialState() const { return this->m_full_state_x0; }

    /// Get the vector of modal coordinates (positions).
    ChVectorDynamic<>& GetModalCoordinatesPosLevel() { return this->modal_q; }

    /// Get the vector of time derivatives of the modal coordinates (velocities).
    ChVectorDynamic<>& GetModalCoordinatesVelLevel() { return this->modal_q_dt; }

    /// Get the vector of 2nd time derivatives of the modal coordinates (accelerations).
    ChVectorDynamic<>& GetModalCoordinatesAccLevel() { return this->modal_q_dtdt; }

    // CONTAINER FUNCTIONS

    /// Remove all inserted items: bodies, links, etc., both boundary and internal.
    void Clear();

    /// Attach an internal body to this modal assembly.
    void AddInternalBody(std::shared_ptr<ChBody> body);

    /// Attach an internal link to this modal assembly.
    ///  - AddInternalLink(): to link "boundary nodes" with "internal nodes", or "internal nodes" with "internal nodes",
    ///  which will be reduced;
    ///  - AddLink(): to link "boundary nodes" with "boundary nodes", which will be computed and updated in the full
    ///  state.
    void AddInternalLink(std::shared_ptr<ChLinkBase> link);

    /// Attach an internal ChPhysicsItem object that is not a body, link, or mesh.
    void AddInternalOtherPhysicsItem(std::shared_ptr<ChPhysicsItem> item);

    /// Attach an arbitrary internal ChPhysicsItem (e.g., ChBody, ChParticleCloud, ChLink, etc.) to the modal assembly.
    /// It will take care of adding it to the proper list of internal bodies, links, meshes, or other physics items.
    void AddInternal(std::shared_ptr<ChPhysicsItem> item);

    /// Remove an internal body from this modal assembly.
    void RemoveInternalBody(std::shared_ptr<ChBody> body);
    /// Remove an internal link from this modal assembly.
    void RemoveInternalLink(std::shared_ptr<ChLinkBase> link);
    /// Remove an internal ChPhysicsItem object that is not a body, link, or mesh.
    void RemoveInternalOtherPhysicsItem(std::shared_ptr<ChPhysicsItem> item);
    /// Remove an arbitrary internal ChPhysicsItem from the proper list of internal bodies, links, meshes, or other
    /// physics items.
    void RemoveInternal(std::shared_ptr<ChPhysicsItem> item);

    /// Remove all internal bodies from this modal assembly.
    void RemoveAllInternalBodies();
    /// Remove all internal links from this modal assembly.
    void RemoveAllInternalLinks();
    /// Remove all internal meshes from this modal assembly.
    void RemoveAllInternalMeshes();
    /// Remove all internal physics items not in the body, link, or mesh lists.
    void RemoveAllInternalOtherPhysicsItems();

    /// Get the list of both boundary and internal bodies.
    virtual const std::vector<std::shared_ptr<ChBody>>& GetBodies() const override;
    /// Get the list of both boundary and internal links.
    virtual const std::vector<std::shared_ptr<ChLinkBase>>& GetLinks() const override;
    /// Get the list of both boundary and internal physics items that are not in the body, link, or mesh lists.
    virtual const std::vector<std::shared_ptr<ChPhysicsItem>>& GetOtherPhysicsItems() const override;

    /// Get the list of internal bodies.
    const std::vector<std::shared_ptr<ChBody>>& GetBodiesInternal() const { return internal_bodylist; }
    /// Get the list of internal links.
    const std::vector<std::shared_ptr<ChLinkBase>>& GetLinksInternal() const { return internal_linklist; }
    /// Get the list of internal physics items that are not in the body, link, or mesh lists.
    const std::vector<std::shared_ptr<ChPhysicsItem>>& GetOtherPhysicsItemsInternal() const { return internal_otherphysicslist; }

#ifdef CHRONO_FEA
    /// Attach an internal mesh to this modal assembly.
    void AddInternalMesh(std::shared_ptr<fea::ChMesh> mesh);

    /// Remove an internal mesh from this modal assembly.
    void RemoveInternalMesh(std::shared_ptr<fea::ChMesh> mesh);

    /// Get the list of both boundary and internal meshes.
    virtual const std::vector<std::shared_ptr<fea::ChMesh>>& GetMeshes() const override;

    /// Get the list of internal meshes.
    const std::vector<std::shared_ptr<fea::ChMesh>>& GetMeshesInternal() const { return internal_meshlist; }
#endif

    // STATISTICS

    /// Get the number of internal bodies.
    unsigned int GetNumBodiesInternal() const { return m_num_bodies_internal; }

    /// Get the number of internal links.
    unsigned int GetNumLinksInternal() const { return m_num_links_internal; }

    /// Get the number of internal meshes.
    unsigned int GetNumMeshesInternal() const { return m_num_meshes_internal; }

    /// Get the number of other internal physics items (other than bodies, links, or meshes).
    unsigned int GetNumOtherPhysicsItemsInternal() const { return m_num_otherphysicsitems_internal; }

    /// Get the number of internal coordinates at the position level.
    /// Might differ from GetNumCoordinatesVelInternal in case of quaternions.
    unsigned int GetNumCoordinatesPosInternal() const { return m_num_coords_pos_internal; }

    /// Get the number of internal coordinates at the velocity level.
    /// Might differ from GetNumCoordinatesPosInternal in case of quaternions.
    unsigned int GetNumCoordinatesVelInternal() const { return m_num_coords_vel_internal; }

    /// Get the number of internal scalar constraints.
    unsigned int GetNumConstraintsInternal() const { return m_num_constr_internal; }

    /// Get the number of internal bilateral scalar constraints.
    unsigned int GetNumConstraintsBilateralInternal() const { return m_num_constr_bil_internal; }

    /// Get the number of internal unilateral scalar constraints.
    unsigned int GetNumConstraintsUnilateralInternal() const { return m_num_constr_uni_internal; }

    /// Get the number of boundary bodies.
    unsigned int GetNumBodiesBoundary() const { return m_num_bodies_boundary; }

    /// Get the number of boundary links.
    unsigned int GetNumLinksBoundary() const { return m_num_links_boundary; }

    /// Get the number of boundary meshes.
    unsigned int GetNumMeshesBoundary() const { return m_num_meshes_boundary; }

    /// Get the number of other boundary physics items (other than bodies, links, or meshes).
    unsigned int GetNumOtherPhysicsItemsBoundary() const { return m_num_otherphysicsitems_boundary; }

    /// Get the number of boundary coordinates at the position level.
    /// Might differ from GetNumCoordinatesVelBoundary in case of quaternions.
    unsigned int GetNumCoordinatesPosBoundary() const { return m_num_coords_pos_boundary; }

    /// Get the number of boundary coordinates at the velocity level.
    /// Might differ from GetNumCoordinatesPosBoundary in case of quaternions.
    unsigned int GetNumCoordinatesVelBoundary() const { return m_num_coords_vel_boundary; }

    /// Get the number of boundary scalar constraints.
    unsigned int GetNumConstraintsBoundary() const { return m_num_constr_boundary; }

    /// Get the number of boundary bilateral scalar constraints.
    unsigned int GetNumConstraintsBilateralBoundary() const { return m_num_constr_bil_boundary; }

    /// Get the number of boundary unilateral scalar constraints.
    unsigned int GetNumConstraintsUnilateralBoundary() const { return m_num_constr_uni_boundary; }

    /// Get the number of modal coordinates. Use DoModalReduction() to change it.
    int GetNumCoordinatesModal() const { return m_num_coords_modal; }

    // OTHER FUNCTIONS

    /// Write the mass (M), stiffness (K), damping (R), and constraint Jacobian (Cq) matrices at current configuration.
    /// Assumes the rows/columns of the matrices are ordered as the ChVariable objects used in this modal assembly,
    /// first all the "boundary" variables then all the "internal" variables (or modal variables if switched to modal
    /// reduced state). The sparse matrices are saved in COO format in [path]_M.dat [path]_K.dat [path]_R.dat, and
    /// [path]_Cq.dat. By default, uses 1-based indices (as in Matlab).
    void WriteSubassemblyMatrices(bool save_M, bool save_K, bool save_R, bool save_Cq, const std::string& path, bool one_indexed = true);

    /// Retrieve the stiffness, damping, mass, and constraint Jacobian matrices of the modal assembly.
    /// All the matrices are consistent with the ordering of objects in the modal assembly; first the "boundary"
    /// variables, followed by either the internal variables (if in full state) or the modal variables (if in modal
    /// reduced state). Note that not all loads provide a "stiffness" Jacobian, as this is optional in their
    /// implementation (i.e., -dF/dq is not available in the stiffness matrix for such objects).
    void GetSubassemblyMatrices(ChSparseMatrix* K, ChSparseMatrix* R, ChSparseMatrix* M, ChSparseMatrix* Cq);

    // PHYSICS ITEM INTERFACE

    /// Set the pointer to the parent ChSystem and
    /// also add to the new collision system / remove from the old collision system.
    virtual void SetSystem(ChSystem* m_system) override;

    virtual void SyncCollisionModels() override;

    /// Mark this assembly and all its items, including the internal ones, as not initialized.
    virtual void ResetInitialization() override;

    /// Set the relative tolerance on the change of the forces applied on the internal items, below which the static
    /// correction mode is not recomputed (default: 0, i.e. recompute unless the forces are exactly the same).
    /// A small positive value (e.g. 1e-6) saves a linear solve and the update of the reduced matrices at each
    /// iteration, when the external forces on the internal items are slowly varying, at the price of a small
    /// error in the static correction mode.
    void SetStaticCorrectionTolerance(double rel_tol) { m_static_correction_rel_tol = rel_tol; }

    /// Return true if this assembly and all its items support checkpointing of their internal state.
    /// A reduced modal assembly does not: its floating frame and modal data are not saved.
    virtual bool SupportsCheckpoint() const override;

    /// Count the number of bodies, links, and meshes.
    /// Compute the offsets of object states in the global state.
    /// Assumes that this->offset_x, this->offset_w, and this->offset_L are already set
    /// as starting point for offsetting all the contained sub-objects.
    virtual void Setup() override;

    /// Update all the auxiliary data and children of
    /// bodies, forces, links, given their current state.
    virtual void Update(double time, UpdateFlags update_flags) override;

    /// Set zero speed (and zero accelerations) in state, without changing the position.
    virtual void ForceToRest() override;

    /// Get the number of scalar coordinates (e.g., dimension of the position vector).
    virtual unsigned int GetNumCoordsPosLevel() override { return m_num_coords_pos; }
    /// Get the number of scalar coordinates of variable derivatives (e.g., dimension of the speed vector).
    virtual unsigned int GetNumCoordsVelLevel() override { return m_num_coords_vel; }
    /// Get the number of scalar constraints, if any, in this item.
    virtual unsigned int GetNumConstraints() override { return m_num_constr; }
    /// Get the number of bilateral scalar constraints, if any, in this item.
    virtual unsigned int GetNumConstraintsBilateral() override { return m_num_constr_bil; }
    /// Get the number of unilateral scalar constraints, if any, in this item.
    virtual unsigned int GetNumConstraintsUnilateral() override { return m_num_constr_uni; }

    // (override/implement interfaces for global state vectors, see ChPhysicsItem for comments.)
    virtual void IntStateGather(const unsigned int off_x, ChState& x, const unsigned int off_v, ChStateDelta& v, double& T) override;
    virtual void IntStateScatter(const unsigned int off_x, const ChState& x, const unsigned int off_v, const ChStateDelta& v, const double T, UpdateFlags update_flags) override;
    virtual void IntStateGatherAcceleration(const unsigned int off_a, ChStateDelta& a) override;
    virtual void IntStateScatterAcceleration(const unsigned int off_a, const ChStateDelta& a) override;
    virtual void IntStateGatherReactions(const unsigned int off_L, ChVectorDynamic<>& L) override;
    virtual void IntStateScatterReactions(const unsigned int off_L, const ChVectorDynamic<>& L) override;
    virtual void IntStateIncrement(const unsigned int off_x, ChState& x_new, const ChState& x, const unsigned int off_v, const ChStateDelta& Dv) override;
    virtual void IntStateGetIncrement(const unsigned int off_x, const ChState& x_new, const ChState& x, const unsigned int off_v, ChStateDelta& Dv) override;
    virtual void IntLoadResidual_F(const unsigned int off, ChVectorDynamic<>& R, const double c) override;
    virtual void IntLoadResidual_Mv(const unsigned int off, ChVectorDynamic<>& R, const ChVectorDynamic<>& w, const double c) override;
    virtual void IntLoadLumpedMass_Md(const unsigned int off, ChVectorDynamic<>& Md, double& err, const double c) override;
    virtual void IntLoadResidual_CqL(const unsigned int off_L, ChVectorDynamic<>& R, const ChVectorDynamic<>& L, const double c) override;
    virtual void IntLoadConstraint_C(const unsigned int off, ChVectorDynamic<>& Qc, const double c, const double c_vel, bool do_clamp, double recovery_clamp) override;
    virtual void IntLoadConstraint_Ct(const unsigned int off, ChVectorDynamic<>& Qc, const double c, const double c_vel) override;
    virtual void IntToDescriptor(const unsigned int off_v,
                                 const ChStateDelta& v,
                                 const ChVectorDynamic<>& R,
                                 const unsigned int off_L,
                                 const ChVectorDynamic<>& L,
                                 const ChVectorDynamic<>& Qc) override;
    virtual void IntFromDescriptor(const unsigned int off_v, ChStateDelta& v, const unsigned int off_L, ChVectorDynamic<>& L) override;

    virtual void InjectVariables(ChSystemDescriptor& descriptor) override;

    virtual void InjectConstraints(ChSystemDescriptor& descriptor) override;
    virtual void LoadConstraintJacobians() override;

    virtual void InjectKRMMatrices(ChSystemDescriptor& descriptor) override;
    virtual void LoadKRMMatrices(double Kfactor, double Rfactor, double Mfactor) override;

    // Old bookkeeping system
    /*
    virtual void VariablesFbReset() override;
    virtual void VariablesFbLoadForces(double factor = 1) override;
    virtual void VariablesQbLoadSpeed() override;
    virtual void VariablesFbIncrementMq() override;
    virtual void VariablesQbSetSpeed(double step = 0) override;
    virtual void VariablesQbIncrementPosition(double step) override;
    virtual void ConstraintsBiReset() override;
    virtual void ConstraintsBiLoad_C(double factor = 1, double recovery_clamp = 0.1, bool do_clamp = false) override;
    virtual void ConstraintsBiLoad_Ct(double factor = 1) override;
    virtual void ConstraintsBiLoad_Qc(double factor = 1) override;
    virtual void ConstraintsFbLoadForces(double factor = 1) override;
    virtual void ConstraintsFetch_react(double factor = 1) override;
    */

    /// Get cumulative time for matrix assembly.
    double GetTimeMatrixAssembly() const { return m_timer_matrix_assembly(); }

    /// Get cumulative time for setup.
    double GetTimeSetup() const { return m_timer_setup(); }

    /// Get cumulative time for modal solver.
    double GetTimeModalSolver() const { return m_timer_modal_solver_call(); }

    /// Reset all timers.
    void ResetTimers() {
        m_timer_matrix_assembly.reset();
        m_timer_setup.reset();
        m_timer_modal_solver_call.reset();
        profile.Reset();
    }

    // SERIALIZATION

    /// Method to allow serialization of transient data to archives.
    virtual void ArchiveOut(ChArchiveOut& archive_out) override;

    /// Method to allow deserialization of transient data from archives.
    virtual void ArchiveIn(ChArchiveIn& archive_in) override;

    /// Load a reduced model from the given archive.
    virtual bool LoadReducedModel(ChArchiveIn& archive_in);

    /// Save the reduced model to the given archive.
    virtual bool SaveReducedModel(ChArchiveOut& archive_out) const;

    // SWAP FUNCTION

    /// Swap the contents of the two provided ChModalAssembly objects.
    /// Implemented as a friend (as opposed to a member function) so classes with a ChModalAssembly member can use ADL
    /// when implementing their own swap.
    friend void swap(ChModalAssembly& first, ChModalAssembly& second);

    // PROFILING / BENCHMARKING
    //
    // Wall-clock timers and call counters for the main code sections of the modal assembly.
    // They are public so that benchmarks can easily grab them, e.g.:
    //
    //     modal_assembly->ResetProfile();
    //     ... run the simulation ...
    //     modal_assembly->PrintProfile(std::cout);
    //     double t = modal_assembly->profile.residual_F.GetTimeSeconds();
    //
    // NOTES:
    // - Times are INCLUSIVE: a section that contains other sections (e.g. 'update' contains
    //   'update_floating_frame', 'residual_F' contains 'residual_F_elastic', etc.) also counts their time.
    // - Nested/recursive entries of the same section are counted in 'calls' but timed only at the outermost level.
    // - The overhead of each start/stop is of the order of tens of nanoseconds.

    /// Accumulated time and number of calls for a single code section.
    struct ProfileItem {
        ChTimer timer;                 ///< accumulated wall-clock time
        unsigned long long calls = 0;  ///< number of times the section was entered
        unsigned int depth = 0;        ///< current nesting level (re-entrancy guard)

        void Enter() {
            ++calls;
            if (depth++ == 0)
                timer.start();
        }
        void Exit() {
            if (depth > 0 && --depth == 0)
                timer.stop();
        }
        void Reset() {
            timer.reset();
            calls = 0;
        }

        /// Total accumulated time [s].
        double GetTimeSeconds() const { return timer.GetTimeSeconds(); }
        /// Number of calls.
        unsigned long long GetCalls() const { return calls; }
        /// Average time per call [microseconds].
        double GetMicrosecondsPerCall() const { return calls ? 1e6 * timer.GetTimeSeconds() / double(calls) : 0.0; }
    };

    /// RAII helper: enters a ProfileItem at construction and exits it at destruction.
    class ProfileScope {
      public:
        explicit ProfileScope(ProfileItem& item) : m_item(item) { m_item.Enter(); }
        ~ProfileScope() { m_item.Exit(); }

      private:
        ProfileItem& m_item;
    };

    /// Collection of all timers and counters of a ChModalAssembly.
    struct ProfileStats {
        // ---- Modal reduction phase (executed once, in DoModalReduction) ----
        ProfileItem red_total;             ///< whole DoModalReduction() (version with M,K,Cq matrices, incl. verbose dumps)
        ProfileItem red_get_matrices;      ///< GetSubassemblyMatrices() (only when DoModalReduction fetches them)
        ProfileItem red_local_matrices;    ///< ComputeLocalFullKMCqMatrices(): rotate to frame F and get R
        ProfileItem red_partition;         ///< PartitionLocalSystemMatrices(): blocks B/I, extended matrices
        ProfileItem red_eigensolve;        ///< modal eigenvalue solver
        ProfileItem red_transformation;    ///< ApplyModeAccelerationTransformation() (all of it)
        ProfileItem red_factorization;     ///< assembly + factorization of K_IIc
        ProfileItem red_static_modes;      ///< solves for the static modes Psi_S
        ProfileItem red_dynamic_modes;     ///< solves for the dynamic modes Psi_D (and Herting preparation)
        ProfileItem red_reduced_matrices;  ///< scaling, Psi assembly, M_red and K_red
        ProfileItem red_damping;           ///< R_red via the damping model
        ProfileItem red_projection_init;   ///< first call to ComputeProjectionMatrix() (QR, projectors)


        // ---- Time integration phase (executed many times) ----
        ProfileItem update;                        ///< Update() (any state)
        ProfileItem update_parent;                 ///< ChAssembly::Update() called from Update()
        ProfileItem update_internal_state;         ///< UpdateInternalState() (recover internal nodes)
        ProfileItem update_internal_scatter;       ///< scatter of the recovered state to the internal items (in the above)
        ProfileItem update_floating_frame;         ///< UpdateFloatingFrameOfReference() (Newton loop + velocities)
        ProfileItem ff_constraint_residual;        ///< residual C_F in the Newton loop (includes the 3 items below)
        ProfileItem ff_newton_solve;               ///< Jacobian build + 6x6 solve + frame increment in the Newton loop
        ProfileItem ff_velocity;                   ///< recovery of the floating frame velocity
        ProfileItem update_transformation_matrix;  ///< UpdateTransformationMatrix()
        ProfileItem compute_projection_matrix;     ///< ComputeProjectionMatrix() (every call)
        ProfileItem get_local_deformations;        ///< GetLocalDeformations()
        ProfileItem state_gather;                  ///< IntStateGather()
        ProfileItem state_scatter;                 ///< IntStateScatter() (includes Update)
        ProfileItem corotational_transform;        ///< GetCorotationalTransformation() (all calls)

        ProfileItem residual_F;                 ///< IntLoadResidual_F() (all of it)
        ProfileItem residual_F_parent;          ///< ChAssembly::IntLoadResidual_F() (boundary items)
        ProfileItem residual_F_elastic;         ///< reduced elastic + damping forces
        ProfileItem residual_F_quadvel;         ///< quadratic velocity term (inertial)
        ProfileItem residual_F_internal_loads;  ///< collecting external forces on internal items
        ProfileItem residual_F_gravity;         ///< automatic gravity on boundary/internal items
        ProfileItem residual_F_internal_proj;   ///< projection of internal forces on the reduced coordinates
        ProfileItem static_correction;          ///< UpdateStaticCorrectionMode() (solve)

        ProfileItem residual_Mv;      ///< IntLoadResidual_Mv()
        ProfileItem lumped_mass;      ///< IntLoadLumpedMass_Md()
        ProfileItem to_descriptor;    ///< IntToDescriptor()
        ProfileItem from_descriptor;  ///< IntFromDescriptor()

        ProfileItem load_krm;                ///< LoadKRMMatrices() (all of it, in reduced or full state)
        ProfileItem krm_global;              ///< ComputeModalKRMmatricesGlobal() (all of it)
        ProfileItem krm_static_correction;   ///< update of the blocks of M_red,K_red for static correction
        ProfileItem krm_projection;          ///< P_perp^T * K_red/R_red * P_perp
        ProfileItem krm_geometric_stiffness; ///< geometric stiffness term of modal_K
        ProfileItem krm_inertial_damping;    ///< gyroscopic damping term (O_F * M_red) of modal_R
        ProfileItem krm_nonlinear_inertial;  ///< non-linear inertial terms (only if !SetUseLinearInertialTerm)
        ProfileItem krm_hblock_assembly;     ///< modal_K*Kf + modal_R*Rf + modal_M*Mf into the KRM block


        // ---- Extra counters ----
        unsigned long long ff_newton_iterations = 0;    ///< total Newton iterations spent on the floating frame F
        unsigned long long ff_newton_nonconverged = 0;  ///< number of Newton loops that hit the iteration limit

        /// Named list of all the timed items, in a convenient order for printing.
        std::vector<std::pair<std::string, ProfileItem*>> Items() const {
            ProfileStats* s = const_cast<ProfileStats*>(this);
            return {{"red_total", &s->red_total},
                    {"red_get_matrices", &s->red_get_matrices},
                    {"red_local_matrices", &s->red_local_matrices},
                    {"red_partition", &s->red_partition},
                    {"red_eigensolve", &s->red_eigensolve},
                    {"red_transformation", &s->red_transformation},
                    {"red_factorization", &s->red_factorization},
                    {"red_static_modes", &s->red_static_modes},
                    {"red_dynamic_modes", &s->red_dynamic_modes},
                    {"red_reduced_matrices", &s->red_reduced_matrices},
                    {"red_damping", &s->red_damping},
                    {"red_projection_init", &s->red_projection_init},
                    {"update", &s->update},
                    {"update_parent", &s->update_parent},
                    {"update_internal_state", &s->update_internal_state},
                    {"update_internal_scatter", &s->update_internal_scatter},
                    {"update_floating_frame", &s->update_floating_frame},
                    {"ff_constraint_residual", &s->ff_constraint_residual},
                    {"ff_newton_solve", &s->ff_newton_solve},
                    {"ff_velocity", &s->ff_velocity},
                    {"update_transformation_matrix", &s->update_transformation_matrix},
                    {"compute_projection_matrix", &s->compute_projection_matrix},
                    {"get_local_deformations", &s->get_local_deformations},
                    {"state_gather", &s->state_gather},
                    {"state_scatter", &s->state_scatter},
                    {"corotational_transform", &s->corotational_transform},
                    {"residual_F", &s->residual_F},
                    {"residual_F_parent", &s->residual_F_parent},
                    {"residual_F_elastic", &s->residual_F_elastic},
                    {"residual_F_quadvel", &s->residual_F_quadvel},
                    {"residual_F_internal_loads", &s->residual_F_internal_loads},
                    {"residual_F_gravity", &s->residual_F_gravity},
                    {"residual_F_internal_proj", &s->residual_F_internal_proj},
                    {"static_correction", &s->static_correction},
                    {"residual_Mv", &s->residual_Mv},
                    {"lumped_mass", &s->lumped_mass},
                    {"to_descriptor", &s->to_descriptor},
                    {"from_descriptor", &s->from_descriptor},
                    {"load_krm", &s->load_krm},
                    {"krm_global", &s->krm_global},
                    {"krm_static_correction", &s->krm_static_correction},
                    {"krm_projection", &s->krm_projection},
                    {"krm_geometric_stiffness", &s->krm_geometric_stiffness},
                    {"krm_inertial_damping", &s->krm_inertial_damping},
                    {"krm_nonlinear_inertial", &s->krm_nonlinear_inertial},
                    {"krm_hblock_assembly", &s->krm_hblock_assembly}};
        }

        /// Reset all timers and counters.
        void Reset() {
            for (const auto& item : Items())
                item.second->Reset();
            ff_newton_iterations = 0;
            ff_newton_nonconverged = 0;
        }

        /// Print a table with total time [s], number of calls and average time per call [us], for all the sections
        /// that were entered at least once.
        void Print(std::ostream& out) const {
            out << std::left << std::setw(34) << "ChModalAssembly profile" << std::right << std::setw(14)
                << "total [s]" << std::setw(14) << "calls" << std::setw(16) << "avg [us/call]" << "\n";
            for (const auto& item : Items()) {
                if (item.second->calls == 0)
                    continue;
                out << std::left << std::setw(34) << item.first << std::right << std::setw(14) << std::fixed
                    << std::setprecision(6) << item.second->GetTimeSeconds() << std::setw(14) << item.second->calls
                    << std::setw(16) << std::setprecision(2) << item.second->GetMicrosecondsPerCall() << "\n";
            }
            out << "floating frame Newton iterations: " << ff_newton_iterations
                << "  (non-converged loops: " << ff_newton_nonconverged << ")\n";
            out.unsetf(std::ios_base::floatfield);
        }
    };

    ProfileStats profile;  ///< timers and counters (public for easy access in benchmarks)

    /// Reset all timers and counters of the profile.
    void ResetProfile() { profile.Reset(); }

    /// Print the profile table.
    void PrintProfile(std::ostream& out) const { profile.Print(out); }


  private:
    /// Set the model as reduced. Cannot go back (from reduced to full state) for now.
    void FlagModelAsReduced();

    /// Initialize the modal assembly: (1) the initial undeformed configuration; (2) the floating frame F.
    void Initialize();

    /// Compute the undamped modes from M and K matrices. Used by DoModalReduction().
    template <typename EigensolverType>
    bool ComputeModesExternalData(const ChSparseMatrix& full_M,
                                  const ChSparseMatrix& full_K,
                                  const ChSparseMatrix& full_Cq,
                                  const ChModalSolverUndamped<EigensolverType>& modal_solver);

    /// Compute the mass properties of the assembly.
    /// Used to initialize the floating frame F.
    void ComputeMassCenterFrame();

    /// Calculate the projection matrix.
    void ComputeProjectionMatrix();

    /// Update the floating frame of reference F.
    void UpdateFloatingFrameOfReference();

    /// Update the transformation matrices used in the modal method.
    void UpdateTransformationMatrix();

    /// Same as UpdateTransformationMatrix(), but using an already gathered state snapshot x_mod = [qB; eta].
    void UpdateTransformationMatrix(const ChState& x_mod);

    /// Compute only the local elastic displacement e_locred = [qB^bar; eta] from the state snapshot x_mod = [qB; eta].
    /// This is the part of GetLocalDeformations() needed by the Newton iteration for the floating frame F.
    void ComputeLocalElasticDisplacement(const ChState& x_mod, ChVectorDynamic<>& e_locred);

    /// Recover the local M, K, Cq matrices, which are required in the modal analysis.
    void ComputeLocalFullKMCqMatrices(ChSparseMatrix& full_M, ChSparseMatrix& full_K, ChSparseMatrix& full_Cq);

    /// Prepare the sub-block matrices of M, K, R, Cq in the local frame of F.
    void PartitionLocalSystemMatrices();

    /// Update the static correction mode if SetUseStaticCorrection(true),
    /// in case of external forces imposed on the internal bodies and nodes.
    void UpdateStaticCorrectionMode();

    /// Compute PTAP = P_perp_0^T * A * P_perp_0 exploiting that P_perp_0 = I - U_locred_0 * Q_0 is a rank-6 update of the
    /// identity (cost O(6 n^2) instead of O(n^3)).
    void ComputePerpProjection(const ChMatrixDynamic<>& A, ChMatrixDynamic<>& PTAP) const;

    /// Compute the constant matrix m_gravity_G, such that the gravity forces in the local frame F, for all boundary and
    /// internal items, are m_gravity_G * (gravity in the local frame F).
    void ComputeGravityLoadMatrix();

    /// Compute the modal M, R, K, Cq matrices, which are the tangent matrices used in the time stepper.
    void ComputeModalKRMmatricesGlobal(double Kfactor = 1.0, double Rfactor = 1.0, double Mfactor = 1.0);

    /// [INTERNAL USE ONLY]
    /// Both Herting and Craig-Bampton reductions are implemented in this function.
    void ApplyModeAccelerationTransformation(const ChModalDamping& damping_model = ChModalDampingNone());

    /// Compute the increment of the modal assembly (the increment of the current configuration with respect
    /// to the initial "undeformed" configuration), and also get the current speed.
    /// u_locred = P_W^T*[\delta qB; \delta eta]: corotated local displacement.
    /// e_locred = [qB^bar; eta]: local elastic displacement vector.
    /// edt_locred = [qB^bar_dt; eta_dt]: local elastic velocity vector.
    /// u_locred, e_locred and edt_locred are all expressed in the local floating frame of reference F.
    void GetLocalDeformations(ChVectorDynamic<>& u_locred, ChVectorDynamic<>& e_locred, ChVectorDynamic<>& edt_locred);

    /// Internal use only. Compute P_W * H * P_W^T.
    ChMatrixDynamic<> GetCorotationalTransformation(const ChMatrixDynamic<>& H);

    /// Internal use only. Compute v_W = P_W * v_F.
    ChVectorDynamic<> TransformCorotationalToAbs(const ChVectorDynamic<>& v_F);

    /// Internal use only. Compute v_F = P_W^T * v_W.
    ChVectorDynamic<> TransformAbsToCorotational(const ChVectorDynamic<>& v_W);

    /// Run the specified initialization phase on all items, including the internal ones.
    virtual void InitializeChildren(InitPhase phase) override;

    /// Collect pointers to all items, including the internal ones.
    virtual void CollectItems(std::vector<ChPhysicsItem*>& items) const override;

    /// Run both initialization phases on all items not yet initialized, including the internal ones.
    void InitializeItems();

    /// Resize the modal matrices and hook up the variables to the M, K, R block for the solver. To be called every
    /// time the number of modes of the modal reduction (m_num_coords_modal) changes.
    void SetupModalData(unsigned int nmodes_reduction);

    // list of BOUNDARY items: [no data, just use the body list, link list, etc. in parent ChAssembly class.]

    // list of INTERNAL items:
    std::vector<std::shared_ptr<ChBody>> internal_bodylist;                 ///< list of internal rigid bodies
    std::vector<std::shared_ptr<ChLinkBase>> internal_linklist;             ///< list of internal joints (links)
    std::vector<std::shared_ptr<ChPhysicsItem>> internal_otherphysicslist;  ///< list of internal other physics objects

    // dummy vectors to provide seamless behavior in either full or reduced state
    mutable std::vector<std::shared_ptr<ChBody>> bodylist_total;                 ///< list of boundary and internal rigid bodies
    mutable std::vector<std::shared_ptr<ChLinkBase>> linklist_total;             ///< list of boundary and internal links
    mutable std::vector<std::shared_ptr<ChPhysicsItem>> otherphysicslist_total;  ///< list of boundary and internal other physics objects

#ifdef CHRONO_FEA
    std::vector<std::shared_ptr<fea::ChMesh>> internal_meshlist;       ///< list of internal meshes
    mutable std::vector<std::shared_ptr<fea::ChMesh>> meshlist_total;  ///< list of boundary and internal meshes
#endif

    // MODAL:
    ChVariablesGenericDiagonalMass* modal_variables;  ///< variables for the modal coordinates
    ChKRMBlock modal_Hblock;                          ///< block of the modal K, R, M matrices for the solver
    ChVectorDynamic<> modal_q;       ///< modal coordinates
    ChVectorDynamic<> modal_q_dt;    ///< modal velocities
    ChVectorDynamic<> modal_q_dtdt;  ///< modal accelerations

    ChMatrixDynamic<> modal_M;          ///< tangent mass matrix in the modal reduced state
    ChMatrixDynamic<> modal_K;          ///< tangent stiffness matrix in the modal reduced state
    ChMatrixDynamic<> modal_R;          ///< tangent damping matrix in the modal reduced state
    ChMatrixDynamic<> Psi;              ///< mode transformation matrix
    ChMatrixDynamic<> Psi_S;            ///< static mode transformation matrix - corresponding to internal DOFs
    ChMatrixDynamic<> Psi_D;            ///< dynamic mode transformation matrix - corresponding to internal DOFs
    ChMatrixDynamic<> Psi_Cor;          ///< static correction mode - corresponding to internal DOFs
    ChMatrixDynamic<> Psi_S_LambdaI;    ///< static mode transformation matrix - corresponding to internal Lagrange multipliers
    ChMatrixDynamic<> Psi_D_LambdaI;    ///< dynamic mode transformation matrix - corresponding to internal Lagrange multipliers
    ChMatrixDynamic<> Psi_Cor_LambdaI;  ///< static correction mode - corresponding to internal Lagrange multipliers

    std::shared_ptr<ChDirectSolverLS> m_solver_invKIIc;  ///< linear solver for K_IIc^{-1}

    // results of the eigenvalue analysis performed in DoModalReduction() (cleared once the reduction is complete):
    ChMatrixDynamic<std::complex<double>> m_modal_eigvect;  ///< eigenvectors
    ChVectorDynamic<std::complex<double>> m_modal_eigvals;  ///< eigenvalues
    ChVectorDynamic<double> m_modal_freq;                   ///< undamped natural frequencies [Hz]
    ChVectorDynamic<double> m_modal_damping_ratios;         ///< damping ratios

    // floating frame of reference F
    bool is_initialized = false;        ///< true if the initial configuration and the floating frame F are initialized
    ChFrameMoving<> cog_frame;          ///< center of mass frame of reference
    ChFrameMoving<> floating_frame_F0;  ///< floating frame of reference F in the initial undeformed configuration
    ChFrameMoving<> floating_frame_F;   ///< floating frame of reference F in the deformed configuration
    // ChFrameMoving<> floating_frame_F_old;
    ChVectorDynamic<> m_res_CF;  ///< residual of the six constraint equations on the floating frame F
    double m_tol_CF = 0;         ///< tolerance of the Newton-Raphson iteration for the floating frame F (0: set automatically)

    ChState m_full_state_x0;  ///< full state snapshot of assembly in the initial undeformed configuration
    ChState m_full_state_x;   ///< full state snapshot of assembly in the deformed configuration

    // projection matrices
    ChSparseMatrix U_locred;                 ///< rigid-body modes of the reduced modal assembly in the deformed configuration
    ChSparseMatrix U_locred_0;               ///< rigid-body modes of the reduced modal assembly in the initial configuration
    ChMatrixDynamic<> Q_0;                   ///< mapping matrix for the displacement of the floating frame F (constant)
    ChMatrixDynamic<> P_parallel_0;          ///< parallel projector (constant)
    ChMatrixDynamic<> P_perp_0;              ///< perpendicular projector (constant)
    bool is_projection_initialized = false;  ///< true if the projection matrices are initialized

    ChMatrixDynamic<> m_U0T_M;     ///< cache of U_locred_0^T * M_red (6 x n), used in the Newton iteration for F
    bool m_U0T_M_valid = false;    ///< false if m_U0T_M must be recomputed (M_red changed or model just loaded)

    // rigid-body modes in local frame F
    ChSparseMatrix Uloc_B;  ///< rigid-body modes of the boundary part in the deformed configuration
    ChSparseMatrix Uloc_I;  ///< rigid-body modes of the internal part in the deformed configuration

    // corotational transformation matrices
    ChMatrixDynamic<> P_F;  ///< rotation matrix for the floating frame F, = diag[R_F, I]

    ChVectorDynamic<> m_full_forces_internal;  ///< external forces imposed on the internal items. These forces are
                                               ///< eventually transformed into modal forces and applied on the
                                               ///< reduced modal assembly.

    // full system matrices in the local floating frame of reference F
    ChSparseMatrix full_M_loc;   ///< full mass matrix in the local frame F
    ChSparseMatrix full_K_loc;   ///< full stiffness matrix in the local frame F
    ChSparseMatrix full_R_loc;   ///< full damping matrix in the local frame F
    ChSparseMatrix full_Cq_loc;  ///< full constraint Jacobian in the local frame F

    // the extended K M R matrices for modal assembly with constraints
    ChSparseMatrix full_K_loc_ext;  ///< [Kloc, CqIloc^T; CqIloc, 0]
    ChSparseMatrix full_M_loc_ext;  ///< [Mloc, 0; 0, 0]

    // reduced system matrices in the local floating frame of reference F
    ChMatrixDynamic<> M_red;  ///< Psi^T * full_M_loc_ext * Psi
    ChMatrixDynamic<> K_red;  ///< Psi^T * full_K_loc_ext * Psi
    ChMatrixDynamic<> R_red;  ///< Psi^T * full_R_loc_ext * Psi

    // cache the partitioned M, K block matrices for the sake of the computation of M_red, K_red
    ChSparseMatrix M_BB_loc;  ///< boundary-boundary block of the local mass matrix
    ChSparseMatrix M_BI_loc;  ///< boundary-internal block of the local mass matrix
    ChSparseMatrix M_IB_loc;  ///< internal-boundary block of the local mass matrix
    ChSparseMatrix M_II_loc;  ///< internal-internal block of the local mass matrix
    ChSparseMatrix K_BB_loc;  ///< boundary-boundary block of the local stiffness matrix
    ChSparseMatrix K_BI_loc;  ///< boundary-internal block of the local stiffness matrix
    ChSparseMatrix K_IB_loc;  ///< internal-boundary block of the local stiffness matrix
    ChSparseMatrix K_II_loc;  ///< internal-internal block of the local stiffness matrix
    // ChSparseMatrix R_II_loc;  // for test. todo: remove
    ChSparseMatrix Cq_IB_loc;  ///< block of the local constraint Jacobian (internal constraints, boundary coordinates)
    ChSparseMatrix Cq_II_loc;  ///< block of the local constraint Jacobian (internal constraints, internal coordinates)
    ChSparseMatrix Cq_I_loc;   ///< local constraint Jacobian of the internal constraints (all coordinates)

    ChSparseMatrix MBI_PsiST_MII;  ///< intermediate matrix frequently used when SetUseStaticCorrection(true)
    ChMatrixDynamic<> PTKredP;     ///< intermediate matrix, = P_perp_0^T * K_red * P_perp_0, which needs to be
                                   ///< recomputed if the static correction is used
    ChMatrixDynamic<> PTRredP;     ///< intermediate matrix, = P_perp_0^T * R_red * P_perp_0, which might need to be
                                   ///< recomputed if the static correction is used
    bool m_PTKredP_valid = false;  ///< false if PTKredP must be recomputed (K_red changed)
    bool m_PTRredP_valid = false;  ///< false if PTRredP must be recomputed (R_red changed)

    bool m_static_correction_dirty = false;  ///< true if Psi_Cor changed after the last update of the static correction
                                             ///< blocks of M_red and K_red

    ChVectorDynamic<> m_f_loc_last;             ///< local forces on the internal items used for the last static correction solve
    double m_static_correction_rel_tol = 0;     ///< relative change of the forces below which the static correction mode is
                                                ///< not recomputed (0: recompute unless the forces are exactly the same)

    ChMatrixDynamic<> m_gravity_G;     ///< (n_B+n_I) x 3 matrix such that the local gravity forces = G * (local gravity)
    bool m_gravity_G_valid = false;    ///< false if m_gravity_G must be recomputed

    ReductionType m_modal_reduction_type = ReductionType::CRAIG_BAMPTON;  ///< modal reduction method (default: Craig-Bampton)

    bool m_is_model_reduced = false;  ///< flag to indicate whether in the modal "reduced" state

    bool m_verbose = false;  ///< enable verbose output

    bool m_internal_nodes_update = false;  ///< flag to indicate whether the internal nodes will update for
                                           ///< visualization/post-processing

    bool m_internal_nodes_on_demand = false;  ///< if true, internal nodes are updated only by explicit calls to
                                              ///< UpdateInternalState() (see SetInternalNodesUpdateOnDemand)

    bool m_modal_automatic_gravity = true;  ///< enable the automatic gravity load in the modal reduced state

    bool m_use_linear_inertial_term = true;  ///< use the linear assumption for the inertial terms (see SetUseLinearInertialTerm)

    double m_scaling_factor_CqI = 1.0;  ///< scaling factor on the internal part of Cq, to improve the numerical stability

    // Statistics:

    // INTERNAL bodies, meshes etc. are NOT considered in equations of motion. These are
    // used anyway when computing modal analysis for component mode synthesis.
    unsigned int m_num_bodies_internal;             ///< number of internal bodies
    unsigned int m_num_links_internal;              ///< number of internal links
    unsigned int m_num_meshes_internal;             ///< number of internal meshes
    unsigned int m_num_otherphysicsitems_internal;  ///< number of internal other physics items

    unsigned int m_num_coords_pos_internal;  ///< number of scalar coordinates at position level for all active internal objects
    unsigned int m_num_coords_vel_internal;  ///< number of scalar coordinates at velocity level for all active internal objects

    unsigned int m_num_constr_internal;      ///< number of scalar constraints (velocity level), for all active internal objects
    unsigned int m_num_constr_bil_internal;  ///< number of bilateral scalar constraints (velocity level) of internal objects
    unsigned int m_num_constr_uni_internal;  ///< number of unilateral scalar constraints (velocity level) of internal objects

    // BOUNDARY bodies, meshes etc.: those of the parent class ChAssembly.
    unsigned int m_num_bodies_boundary;             ///< number of boundary bodies
    unsigned int m_num_links_boundary;              ///< number of boundary links
    unsigned int m_num_meshes_boundary;             ///< number of boundary meshes
    unsigned int m_num_otherphysicsitems_boundary;  ///< number of boundary other physics items

    unsigned int m_num_coords_pos_boundary;  ///< number of scalar coordinates at position level for all active boundary objects
    unsigned int m_num_coords_vel_boundary;  ///< number of scalar coordinates at velocity level for all active boundary objects

    unsigned int m_num_constr_boundary;      ///< number of scalar constraints (velocity level), for all active boundary objects
    unsigned int m_num_constr_bil_boundary;  ///< number of bilateral scalar constraints (velocity level) at boundary
    unsigned int m_num_constr_uni_boundary;  ///< number of unilateral scalar constraints (velocity level) at boundary

    // MODES: represent the motion of the modal assembly (internal, boundary nodes)
    unsigned int m_num_coords_modal = 0;  ///< number of scalar coordinates at modal level (position and velocity level are the same)

    unsigned int m_num_coords_static_correction = 0;  ///< number of static correction modes
                                                      ///< (1 if SetUseStaticCorrection(true), 0 otherwise)

    mutable ChTimer m_timer_matrix_assembly;    ///< timer for matrix assembly
    mutable ChTimer m_timer_modal_solver_call;  ///< timer for modal solver calls
    mutable ChTimer m_timer_setup;              ///< timer for setup

    friend class ChSystem;
    friend class ChSystemMulticore;

    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};

template <typename EigensolverType>
bool ChModalAssembly::ComputeModesExternalData(const ChSparseMatrix& full_M,
                                               const ChSparseMatrix& full_K,
                                               const ChSparseMatrix& full_Cq,
                                               const ChModalSolverUndamped<EigensolverType>& modal_solver) {
    // SOLVE EIGENVALUE
    // for undamped system
    // - Must work with large dimension and sparse matrices only
    // - Must work also in free-free cases, with 6 rigid body modes at 0 frequency.

    ProfileScope prof(profile.red_eigensolve);
    m_timer_modal_solver_call.start();
    modal_solver.Solve(full_K, full_M, full_Cq, m_modal_eigvect, m_modal_eigvals, m_modal_freq);
    m_timer_modal_solver_call.stop();

    return true;
}

template <typename EigensolverType>
void ChModalAssembly::DoModalReduction(const ChModalSolverUndamped<EigensolverType>& modal_solver, const ChModalDamping& damping_model) {
    if (m_is_model_reduced)
        return;

    // 1) fetch the full (not reduced) mass and stiffness
    ChSparseMatrix full_K, full_M, full_Cq;
    {
        ProfileScope prof(profile.red_get_matrices);
        GetSubassemblyMatrices(&full_K, nullptr, &full_M, &full_Cq);
    }

    // 2) compute modal reduction from full_M, full_K
    this->DoModalReduction(full_M, full_K, full_Cq, modal_solver, damping_model);
}

template <typename EigensolverType>
void ChModalAssembly::DoModalReduction(ChSparseMatrix& full_M,
                                       ChSparseMatrix& full_K,
                                       ChSparseMatrix& full_Cq,
                                       const ChModalSolverUndamped<EigensolverType>& modal_solver,
                                       const ChModalDamping& damping_model) {
    if (m_is_model_reduced)
        return;

    ProfileScope prof_total(profile.red_total);

    InitializeItems();
    Setup();
    Update(ChTime, UpdateFlags::UPDATE_ALL);

    Initialize();

    // in modal reduced state, m_modal_automatic_gravity overwrites the gravity settings for both boundary and internal
    // meshes.
    if (m_modal_automatic_gravity) {
        // Note: the gravity on boundary bodies (ChBody) cannot turn off via SetAutomaticGravity()!
        for (auto& mesh_boundary : meshlist)
            mesh_boundary->SetAutomaticGravity(false);
        for (auto& mesh_internal : internal_meshlist)
            mesh_internal->SetAutomaticGravity(false);
    }

    // recover the local M,K,Cq (full_M_loc, full_K_loc, full_Cq_loc) matrices
    // through rotating back to the local frame of F
    {
        ProfileScope prof(profile.red_local_matrices);
        ComputeLocalFullKMCqMatrices(full_M, full_K, full_Cq);
    }

    // prepare sub-block matrices of M K R
    {
        ProfileScope prof(profile.red_partition);
        PartitionLocalSystemMatrices();
    }

    //// start of modal reduction transformation
    // 1) compute eigenvalue and eigenvectors
    if (m_modal_reduction_type == ReductionType::HERTING) {
        if (modal_solver.GetNumRequestedModes() < 6) {
            std::cout << "*** At least six rigid-body modes are required for the HERTING modal reduction. "
                      << "The default settings are used." << std::endl;
            throw std::runtime_error("Herting reduction method requires at least six rigid-body modes.");
        }

        ComputeModesExternalData(full_M_loc, full_K_loc, full_Cq_loc, modal_solver);

    } else if (m_modal_reduction_type == ReductionType::CRAIG_BAMPTON) {
        ComputeModesExternalData(M_II_loc, K_II_loc, Cq_II_loc, modal_solver);

    } else {
        std::cerr << "Wrong modal reduction method requested." << std::endl;
        throw std::invalid_argument("Wrong modal reduction method requested.");
    }

    if (m_verbose) {
        if (m_modal_reduction_type == ReductionType::HERTING)
            std::cout << "*** Herting reduction is used." << std::endl;
        else
            std::cout << "*** Craig-Bampton reduction is used." << std::endl;

        for (unsigned int i = 0; i < m_modal_eigvals.size(); ++i)
            std::cout << " Undamped mode n." << i + 1 << "  Frequency [Hz]: " << m_modal_freq(i) << std::endl;
    }

    // 2) bound ChVariables etc. to the modal coordinates, resize matrices, set as modal mode
    FlagModelAsReduced();
    SetupModalData(m_modal_eigvect.cols());

    // 3) compute the transformation matrices, also the local rigid-body modes
    UpdateTransformationMatrix();

    // 4) do the Mode Acceleration reduction as in Sonneville2021
    {
        ProfileScope prof(profile.red_transformation);
        ApplyModeAccelerationTransformation(damping_model);
    }
    //// end of modal reduction transformation

    // initialize the projection matrices
    ComputeProjectionMatrix();

    // initialize the modal K R M matrices
    ComputeModalKRMmatricesGlobal();

    // Debug dump data. ***TODO*** remove
    if (m_verbose) {
        std::ofstream filePsi("dump_modal_Psi.dat");
        filePsi << std::setprecision(12) << std::scientific;
        StreamOut(Psi, filePsi);
        std::ofstream fileM("dump_modal_M.dat");
        fileM << std::setprecision(12) << std::scientific;
        StreamOut(modal_M, fileM);
        std::ofstream fileK("dump_modal_K.dat");
        fileK << std::setprecision(12) << std::scientific;
        StreamOut(modal_K, fileK);
        std::ofstream fileR("dump_modal_R.dat");
        fileR << std::setprecision(12) << std::scientific;
        StreamOut(modal_R, fileR);

        std::ofstream fileM_red("dump_reduced_M.dat");
        fileM_red << std::setprecision(12) << std::scientific;
        StreamOut(M_red, fileM_red);
        std::ofstream fileK_red("dump_reduced_K.dat");
        fileK_red << std::setprecision(12) << std::scientific;
        StreamOut(K_red, fileK_red);
        std::ofstream fileR_red("dump_reduced_R.dat");
        fileR_red << std::setprecision(12) << std::scientific;
        StreamOut(R_red, fileR_red);
    }
}

/// @} modal

}  // end namespace modal

CH_CLASS_VERSION(modal::ChModalAssembly, 0)

}  // end namespace chrono

#endif
