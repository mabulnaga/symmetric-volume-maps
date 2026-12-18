"""Python/C++ port of the landmark demo of Abulnaga et al. (TOG 2023)."""

import argparse
import ctypes
from pathlib import Path
import time

import numpy as np
import open3d as o3d
from scipy.io import loadmat, savemat
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree


ALPHA = .5
BETA = 5.
GAMMA = 25.


class Geometry:
    def __init__(self, library):
        native = ctypes.CDLL(str(Path(library).resolve()))
        pointer = ctypes.c_void_p
        self.energy = native.svm_arap
        self.energy.argtypes = [ctypes.c_int, ctypes.c_int] + [pointer] * 4 + [ctypes.c_int, pointer]
        self.energy.restype = ctypes.c_double
        self.project = native.svm_project_tets
        self.project.argtypes = [ctypes.c_int, pointer, pointer, ctypes.c_int, pointer, pointer, pointer]
        self.project.restype = None

    def distortion(self, mesh, positions, repair=False):
        gradient = np.zeros_like(positions)
        value = self.energy(len(positions), len(mesh.cells), mesh.cells.ctypes.data,
                            mesh.gradients.ctypes.data, mesh.weights.ctypes.data,
                            positions.ctypes.data, repair, gradient.ctypes.data)
        return value, gradient

    def volume_projection(self, mesh, augmented, queries):
        cells = np.full(len(queries), -1, dtype=np.int32)
        bary = np.zeros((len(queries), 4))
        self.project(len(mesh.cells), mesh.cells.ctypes.data, augmented.ctypes.data,
                     len(queries), queries.ctypes.data, cells.ctypes.data, bary.ctypes.data)
        if np.any(cells == -1):
            raise ValueError('SVM simplex projection failed to find a tetrahedron')
        return map_matrix(mesh.cells[cells], bary, len(mesh.vertices))


def boundary_faces(cells):
    faces = cells[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, ids, counts = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    return faces[ids[counts == 1]]


def edge_matrix(vertices, cells):
    return (vertices[cells[:, 1:]] - vertices[cells[:, :1]]).transpose(0, 2, 1)


def scene(vertices, faces):
    projector = o3d.t.geometry.RaycastingScene(nthreads=4)
    projector.add_triangles(o3d.core.Tensor(vertices.astype(np.float32)),
                            o3d.core.Tensor(faces.astype(np.uint32)))
    return projector


class Volume:
    def __init__(self, vertices, cells, faces):
        vertices = np.asarray(vertices, dtype=np.float64)
        self.cells = np.ascontiguousarray(cells, dtype=np.int32)
        rest_edges = edge_matrix(vertices, self.cells)
        orientation = np.linalg.det(rest_edges)
        volume = np.abs(orientation) / 6.
        if not len(volume) or not np.isfinite(volume).all() or np.any(volume == 0):
            raise ValueError('SVM needs a nonempty mesh with finite, nonzero tetrahedron volumes')
        total_volume = volume.sum()
        self.scale = np.cbrt(total_volume)
        self.vertices = np.ascontiguousarray(vertices / self.scale)
        self.orientation = np.sign(orientation)
        self.weights = volume / total_volume
        self.mass = np.bincount(self.cells.ravel(), np.repeat(self.weights / 4., 4), minlength=len(vertices))
        self.gradients = np.empty((len(cells), 4, 3))
        self.gradients[:, 1:] = np.linalg.inv(rest_edges) * self.scale
        self.gradients[:, 0] = -self.gradients[:, 1:].sum(axis=1)
        faces = boundary_faces(self.cells) if faces is None else np.asarray(faces, dtype=np.intp)
        self.boundary = np.unique(faces)
        self.faces = np.searchsorted(self.boundary, faces)
        self.boundary_vertices = self.vertices[self.boundary]
        tri = self.boundary_vertices[self.faces]
        area = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) / 2.
        self.area = np.bincount(self.faces.ravel(), np.repeat(area / (3. * area.sum()), 3),
                                minlength=len(self.boundary))
        self.scene = scene(self.boundary_vertices, self.faces)

    def inverted(self, vertices):
        return np.linalg.det(edge_matrix(vertices, self.cells)) * self.orientation <= 0.


def map_matrix(ids, weights, n_vertices):
    n_rows, stride = ids.shape
    matrix = csr_matrix((weights.ravel(), ids.ravel(), np.arange(n_rows + 1) * stride),
                        shape=(n_rows, n_vertices))
    matrix.eliminate_zeros()
    return matrix


def landmark_initialization(src, tgt, src_ids, tgt_ids):
    seed12 = tgt_ids[cKDTree(src[src_ids]).query(src)[1]]
    # MATLAB knnsearch chooses the first vertex among coincident matches.
    unique, first = np.unique(tgt[seed12], axis=0, return_index=True)
    seed21 = first[cKDTree(unique).query(tgt)[1]]
    return (map_matrix(seed12[:, None], np.ones((len(src), 1)), len(tgt)),
            map_matrix(seed21[:, None], np.ones((len(tgt), 1)), len(src)))


def squared_term(residual, weights):
    half_gradient = weights[:, None] * residual
    return np.sum(residual * half_gradient), 2. * half_gradient


def boundary_energy(src, tgt, image):
    positions = image[src.boundary]
    closest = tgt.scene.compute_closest_points(o3d.core.Tensor(positions.astype(np.float32)), nthreads=4)
    forward, force = squared_term(positions - closest['points'].numpy(), GAMMA * src.area)
    moving = scene(positions, src.faces)
    hit = moving.compute_closest_points(o3d.core.Tensor(tgt.boundary_vertices.astype(np.float32)), nthreads=4)
    tri = hit['primitive_ids'].numpy()
    uv = hit['primitive_uvs'].numpy().astype(float)
    if np.any(tri >= len(src.faces)) or not np.isfinite(uv).all():
        raise ValueError('SVM reverse boundary projection returned an invalid triangle')
    ids = src.faces[tri]
    bary = np.column_stack((1. - uv.sum(axis=1), uv))
    projected = np.einsum('ij,ijk->ik', bary, positions[ids])
    reverse, derivative = squared_term(projected - tgt.boundary_vertices, 10. * GAMMA * tgt.area)
    gradient = np.zeros_like(image)
    for axis in range(3):
        force[:, axis] += np.bincount(ids.ravel(), (bary * derivative[:, axis, None]).ravel(),
                                      minlength=len(src.boundary))
    gradient[src.boundary] = force
    return forward + reverse, gradient


def objective(source, target, native, map12, map21, flat):
    a, b = np.split(flat.reshape(-1, 3), [len(source.vertices)])
    ea, da = native.distortion(source, a)
    eb, db = native.distortion(target, b)
    ra, dra = squared_term(map12 @ b - source.vertices, (1. - ALPHA) * source.mass)
    rb, drb = squared_term(map21 @ a - target.vertices, (1. - ALPHA) * target.mass)
    qa, dqa = squared_term(a - map12 @ target.vertices, BETA * source.mass)
    qb, dqb = squared_term(b - map21 @ source.vertices, BETA * target.mass)
    pa, dpa = boundary_energy(source, target, a)
    pb, dpb = boundary_energy(target, source, b)
    return (ALPHA * (ea + eb) + ra + rb + qa + qb + pa + pb,
            np.concatenate((ALPHA * da + map21.T @ drb + dqa + dpa,
                            ALPHA * db + map12.T @ dra + dqb + dpb)).ravel())


def update_map(src, tgt, a, b, native):
    # For fixed coordinates each row minimizes the joint reversibility and split energy in R^6.
    augmented = np.hstack((np.sqrt(1. - ALPHA) * b, np.sqrt(BETA) * tgt.vertices))
    queries = np.hstack((np.sqrt(1. - ALPHA) * src.vertices, np.sqrt(BETA) * a))
    return native.volume_projection(tgt, augmented, queries)


def alternating_fit(source, target, native, a, b, map12, map21, phase):
    x = np.concatenate((a, b)).ravel()
    previous = np.inf
    print(f'SVM phase {phase} starting coordinate and simplex updates', flush=True)
    for iteration in range(1, 52):
        def loss(positions):
            return objective(source, target, native, map12, map21, positions)

        energy, _ = loss(x)
        budget, tolerance = (1000, 2.e-6) if iteration < 5 else (400, 2.e-5)
        fit = minimize(loss, x, method='L-BFGS-B', jac=True,
                       options={'gtol': tolerance, 'maxfun': budget, 'maxiter': budget})
        if not np.isfinite(fit.fun) or not np.isfinite(fit.x).all():
            raise ValueError('SVM coordinate solve returned nonfinite vertices')
        x = fit.x
        a, b = np.split(x.reshape(-1, 3), [len(source.vertices)])
        map12 = update_map(source, target, a, b, native)
        map21 = update_map(target, source, b, a, native)
        gradient = np.linalg.norm(fit.jac)
        print(f'SVM phase {phase} iteration {iteration} objective {fit.fun:.9g} '
              f'gradient {gradient:.4g} evaluations {fit.nfev}', flush=True)
        if iteration >= 40 and (gradient <= 1.e-5 or abs(energy - previous) <= 1.e-6):
            break
        previous = fit.fun
    return a, b, map12, map21


def repair(source, target, a, b, native, post):
    meshes = (source, target)
    images = (a.copy(), b.copy())
    before = [int(mesh.inverted(image).sum()) for mesh, image in zip(meshes, images)]
    for _ in range(5 if post else 1):
        free = []
        for mesh, image in zip(meshes, images):
            inverted = mesh.inverted(image)
            active = np.unique(mesh.cells[inverted])
            if not post:
                marked = np.zeros(len(image), dtype=bool)
                marked[active] = True
                active = np.unique(mesh.cells[marked[mesh.cells].any(axis=1)])
            free.append(active)
        if not (len(free[0]) or len(free[1])):
            break

        def set_free(positions):
            parts = np.split(positions.reshape(-1, 3), [len(free[0])])
            for image, active, part in zip(images, free, parts):
                image[active] = part

        def loss(positions):
            set_free(positions)
            da, ga = native.distortion(source, images[0], repair=post)
            db, gb = native.distortion(target, images[1], repair=post)
            return da + db, np.concatenate((ga[free[0]], gb[free[1]])).ravel()

        initial = np.concatenate((images[0][free[0]], images[1][free[1]])).ravel()
        budget = 100 if post else 1000
        placed = minimize(loss, initial, method='L-BFGS-B', jac=True,
                          options={'gtol': 2.e-6, 'maxfun': budget, 'maxiter': budget})
        if not np.isfinite(placed.fun) or not np.isfinite(placed.x).all():
            raise ValueError('SVM inversion repair diverged')
        set_free(placed.x)
    after = [int(mesh.inverted(image).sum()) for mesh, image in zip(meshes, images)]
    print('SVM repair post', post, 'inversions', before, 'to', after, flush=True)
    return images


def solve(data, library):
    src, tgt = data['src_v'], data['tgt_v']
    center = tgt.mean(axis=0)
    src_ids = data['land_src'].ravel().astype(np.intp) - 1
    tgt_ids = (cKDTree(tgt).query(data['land_tgt_xyz'])[1]
               if 'land_tgt_xyz' in data else data['land_tgt'].ravel().astype(np.intp) - 1)
    map12, map21 = landmark_initialization(src, tgt, src_ids, tgt_ids)
    native = Geometry(library)
    source = Volume(src - center, data['src_t'] - 1, data['src_f'] - 1 if 'src_f' in data else None)
    target = Volume(tgt - center, data['tgt_t'] - 1, data['tgt_f'] - 1 if 'tgt_f' in data else None)
    a, b = map12 @ target.vertices, map21 @ source.vertices
    a, b, map12, map21 = alternating_fit(source, target, native, a, b, map12, map21, phase=1)
    a, b = repair(source, target, a, b, native, post=False)
    a, b, _, _ = alternating_fit(source, target, native, a, b, map12, map21, phase=2)
    a, b = repair(source, target, a, b, native, post=True)
    return a * target.scale + center, b * source.scale + center


def landmark_demo_input(meshes_path, landmarks_path):
    source, target = loadmat(meshes_path, simplify_cells=True)['Mesh']
    anchors = loadmat(landmarks_path, simplify_cells=True)['landmarks']
    return dict(src_v=source['verts'], src_t=source['tets'], src_f=source['boundary_faces'],
                tgt_v=target['verts'], tgt_t=target['tets'], tgt_f=target['boundary_faces'],
                land_src=cKDTree(source['verts']).query(np.atleast_2d(anchors['p1']))[1] + 1,
                land_tgt_xyz=np.atleast_2d(anchors['p2']))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Prepared input MAT or released demo meshes.mat')
    parser.add_argument('output', type=Path)
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--landmarks', type=Path, help='Released landmarks.mat when using demo meshes.mat')
    args = parser.parse_args()
    start = time.perf_counter()
    if args.landmarks:
        data = landmark_demo_input(args.input, args.landmarks)
    else:
        data = loadmat(args.input, variable_names=['src_v', 'src_t', 'src_f', 'tgt_v', 'tgt_t', 'tgt_f',
                                                   'land_src', 'land_tgt', 'land_tgt_xyz'])
    forward, reverse = solve(data, args.library)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    savemat(args.output, dict(pred_v=forward, reverse_v=reverse))
    print('wall_seconds', time.perf_counter() - start, flush=True)


if __name__ == '__main__':
    main()
